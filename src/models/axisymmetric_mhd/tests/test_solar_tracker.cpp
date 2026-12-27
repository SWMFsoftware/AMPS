// tests/test_solar_tracker.cpp
//
// Stage B, group `solar`: the fourteen tracker rows of DECISIONS.md item 30
// (proposal section 13).  The code under test is the read-only tracker of the
// analysis library (amps_mhd/analysis/meridian_tracker.hpp, ideal_jump.hpp).
// No solver runs here.
//
//   track.shock.position      gradient-weighted centre and pressure midpoint
//   track.shock.normal        unit normal from the fitted surface
//   track.shock.speed         normal speed, centred (one-sided at the end cuts)
//   track.shock.compression   density ratio of the four-cell fits
//   track.shock.obliquity     angle between the upstream field and the normal
//   track.contact.position    half-value crossing of the tag, bracketed
//   track.contact.speed       surface speed and material normal velocity
//   track.jump.conservation   the full jump with the four-cell and six-cell fits
//   track.jump.roots          the tracker's ideal jump roots
//   track.admission.classes   fast-shock admission on constructed states
//   track.refused.missing_side   a side that leaves the mesh; a fit that
//                                would cross the contact
//   track.refused.folded_front   a front crossed three times by a ray
//   track.fault.through_jump     fits started inside the layer
//   track.fault.same_plateau     downstream fits taken upstream
//
// and the eight rows of the second reading of the front (DECISIONS.md item
// 40, part C; item 31, reading ae; item 41: its upstream state is the far
// upstream fit), in the families `second` and `inclined`:
//   track.r2.normal, .speed, .compression, .obliquity
//                             the normal fitted over the fixed half-angle,
//                             its normal speed, the compression of the ideal
//                             jump and the obliquity, on the fixture of the
//                             accuracy rows
//   track.r2.inclined.*       the same four on a manufactured front that lies
//                             up to 56 degrees from the radial direction
//   track.r2.first.*          (no vote) the first reading on that fixture
// The families of item 30 do not set the half-angle, so their rows are
// computed exactly as before.
//
// Oracle: the manufactured field R3 (reference/manufactured), whose surfaces,
// normals, speeds and jump states are closed forms plus the independent jump
// roots of reference/planar_jump.  The field is manufactured, not a solution
// of the equations.  Fixtures and measures: item 30, definitions 6, 9 and 10,
// and item 31, reading t with its amendment.  The jump residual of
// track.jump.conservation and of the two fault rows is judged in the frame
// that moves with the surface, over the larger flux (the owner's decision of
// 21 December 2026, DECISIONS.md item 33); the two quotients of the
// laboratory frame are reported beside it.  Units SI; angles in degrees
// where a gate is stated in degrees.  Deterministic, one thread.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "amps_mhd/analysis/ideal_jump.hpp"
#include "amps_mhd/analysis/meridian_tracker.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd_reference/planar_jump.hpp"
#include "amps_mhd_reference_manufactured/cell_means.hpp"
#include "amps_mhd_reference_manufactured/field.hpp"
#include "amps_mhd_reference_manufactured/parameters.hpp"
#include "amps_mhd_reference_manufactured/surfaces.hpp"
#include "support/row_writer.hpp"
#include "support/solar_fixtures.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
namespace Ref = AMPS::MHD::Reference::Manufactured;
namespace RefJump = AMPS::MHD::Reference;

namespace {

using Clock = std::chrono::steady_clock;
using Analysis::TrackStatus;
const double kNaN = std::numeric_limits<double>::quiet_NaN();
const double kDeg = 180.0 / kPi;

// Gates of item 30 (half of each limit of section 16; section 13 for the jump).
const double kPositionGate = 0.005;        // of the radius
const double kNormalGate_deg = 1.0;
const double kSpeedGate = 0.01;            // of the speed
const double kCompressionGate = 0.01;      // of the compression
const double kObliquityGate_deg = 1.0;
const double kContactPositionGate = 0.005; // of the radius
const double kContactSpeedGate = 0.01;     // of the surface speed
const double kRootGate = 1e-8;             // relative
const double kJumpGate = 0.05;             // of the larger flux operand on each side

// Definition 10: 61 cuts at 60 s.
const int kCuts = 61;
const double kCadence_s = 60.0;

const char* const kOracle = "R3: the manufactured front and contact (reference/manufactured) with the jump roots of reference/planar_jump";

std::string Label(const MeridianMesh& mesh) { return std::to_string(mesh.nr()) + "x" + std::to_string(mesh.ntheta()); }

// The larger of two values; a NaN wins, so that a missing value cannot pass.
double Larger(double a, double b) { return (a != a || b != b) ? kNaN : (a > b ? a : b); }

// The cell means of R3 on a mesh at one time, as the tracker's input.
Analysis::TrackerField FieldAt(const MeridianMesh& mesh, const Ref::Parameters& P, double time_s, double* reference_error) {
  const Ref::MeshCellMeans m = Ref::ComputeMeshCellMeans(P, mesh.r_face_m(), mesh.theta_face_rad(), time_s);
  Require(m.n_r == static_cast<std::size_t>(mesh.nr()) && m.n_theta == static_cast<std::size_t>(mesh.ntheta()), "R3 returned another mesh size");
  Analysis::TrackerField f;
  f.time_s = time_s;
  f.rho = m.mean[Ref::kRho];
  f.p = m.mean[Ref::kPressure];
  f.v_r = m.mean[Ref::kVr];
  f.v_theta = m.mean[Ref::kVtheta];
  f.v_phi = m.mean[Ref::kVphi];
  f.B_r = m.mean[Ref::kBr];
  f.B_theta = m.mean[Ref::kBtheta];
  f.B_phi = m.mean[Ref::kBphi];
  f.tag = m.mean[Ref::kTag];
  if (reference_error) *reference_error = std::fmax(*reference_error, m.max_normalized_error);
  return f;
}

Analysis::TrackerOptions OptionsFor(const Ref::Parameters& P) {
  Analysis::TrackerOptions o;  // the widths of definition 9 are the defaults
  o.gamma = P.gamma;
  o.mu0 = P.mu0_H_m;
  return o;
}

// True when a front point holds any state: a fitted component or a pressure midpoint.
bool CarriesState(const Analysis::ShockPoint& p) {
  if (p.sides_available || std::isfinite(p.pressure_midpoint_m)) return true;
  for (const auto* side : {&p.upstream, &p.downstream, &p.upstream_far, &p.downstream_far})
    for (double x : *side)
      if (std::isfinite(x)) return true;
  return false;
}

// ---------------------------------------------------------------------------
// The eight accuracy rows on the default manufactured field
// ---------------------------------------------------------------------------
struct Scores {
  std::string mesh;
  // Judged.
  Worst position, normal, speed, compression, obliquity, contact_position, contact_speed, jump;
  // Reported.
  // jump_near, jump_far and quantity[] are parts of the judged jump residual
  // (frame of the surface): the four-cell fits, the six-cell fits, and each
  // quantity.
  Worst centre, midpoint, one_sided_interior, mass_jump_speed, compression_far, jump_near, jump_far, normal_field, own_operands, ideal_density;
  // The two quotients of the laboratory frame (reported): over the smaller of
  // the two side scales (judged until item 33) and over the largest operand
  // of either side.
  Worst jump_smaller_side, jump_either_side;
  std::array<Worst, Analysis::kJumpQuantities> quantity_smaller_side, quantity_either_side;
  Worst contact_surface_speed, contact_material_velocity;
  std::array<Worst, Analysis::kJumpQuantities> quantity;
  Worst other_width[2];                 // centre against R3 with detection widths 2 and 8
  long other_width_unresolved[2] = {0, 0};
  long front_points = 0, front_unresolved = 0, contact_points = 0, contact_unresolved = 0;
  long bracket_bad = 0, symmetry_bad = 0, not_fast_shock = 0, no_ideal_root = 0;
  long candidates = 0, most_ridges = 0;
  double width_ratio_sum = 0.0;         // measured over exact 0.1-0.9 width of the contact
  double layer_cells_sum = 0.0;         // cells in the front's layer
  double reference_error = 0.0, elapsed_s = 0.0;
  std::string first_unresolved;
};

Scores ScoreMesh(int nr, int ntheta, const Ref::Parameters& P) {
  const auto t0 = Clock::now();
  const MeridianMesh mesh = SolarMesh(nr, ntheta);
  const Analysis::MeridianTracker tracker = Take(Analysis::MeridianTracker::Create(mesh, OptionsFor(P)), "tracker");
  const double h = Ref::LogarithmicStep(mesh.r_face_m());
  Scores s;
  s.mesh = Label(mesh);
  const auto where_at = [&](double t, int j) {
    return s.mesh + ", t = " + Fmt(t) + " s, column " + std::to_string(j) + " (theta " + Fmt(mesh.centroid_theta_rad(j) * kDeg) + " deg)";
  };

  // ---- detection at the 61 cuts; widths 2 and 8 at the first, middle and last cut ----------
  std::vector<Analysis::TrackedCut> cuts;
  for (int n = 0; n < kCuts; ++n) {
    const double t = kCadence_s * n;
    const Analysis::TrackerField field = FieldAt(mesh, P, t, &s.reference_error);
    cuts.push_back(Take(tracker.Detect(field), "detection"));
    s.candidates += static_cast<long>(cuts.back().candidates.size());
    s.most_ridges = std::max<long>(s.most_ridges, cuts.back().ridges);
    if (n % 30 == 0) {
      const int widths[2] = {2, 8};
      for (int k = 0; k < 2; ++k) {
        const Analysis::TrackedCut other = Take(tracker.Detect(field, widths[k]), "detection with another width");
        for (int j = 0; j < ntheta; ++j) {
          const Analysis::ShockPoint& p = other.front[j];
          if (p.status != TrackStatus::resolved) {
            ++s.other_width_unresolved[k];
            continue;
          }
          const double exact = Ref::FrontRadius(P, mesh.centroid_theta_rad(j), t);
          s.other_width[k].Add(std::fabs(p.radius_m - exact) / exact, [&] { return where_at(t, j); });
        }
      }
    }
  }
  Need(tracker.Complete(&cuts), "speeds and jump tests");

  // ---- every column of every cut against R3 at the centroid angle of the column -----------
  for (int n = 0; n < kCuts; ++n) {
    const double t = cuts[n].time_s;
    for (int j = 0; j < ntheta; ++j) {
      const double theta = mesh.centroid_theta_rad(j);
      const auto where = [&] { return where_at(t, j); };
      const Ref::FrontData fd = Ref::ComputeFrontData(P, theta, t);
      const Ref::ContactData cd = Ref::ComputeContactData(P, theta, t);

      // The front.
      const Analysis::ShockPoint& p = cuts[n].front[j];
      ++s.front_points;
      if (p.status != TrackStatus::resolved || !p.jump_available) {
        ++s.front_unresolved;
        if (s.first_unresolved.empty()) s.first_unresolved = where() + ": front " + Analysis::TrackStatusName(p.status);
      } else {
        const double centre = std::fabs(p.radius_m - fd.radius_m) / fd.radius_m;
        const double midpoint = std::fabs(p.pressure_midpoint_m - fd.radius_m) / fd.radius_m;
        s.centre.Add(centre, where);
        s.midpoint.Add(midpoint, where);
        s.position.Add(Larger(centre, midpoint), where);
        // Angle between the two unit normals.
        const double cross = p.normal_r * fd.normal_theta - p.normal_theta * fd.normal_r;
        const double dot = p.normal_r * fd.normal_r + p.normal_theta * fd.normal_theta;
        s.normal.Add(std::fabs(std::atan2(cross, dot)) * kDeg, where);
        // Speed: centred where it exists, one-sided at the two end cuts.
        s.speed.Add(std::fabs(p.normal_speed_m_s - fd.normal_speed_m_s) / std::fabs(fd.normal_speed_m_s), where);
        if (p.has_centered_speed && p.has_one_sided_speed)
          s.one_sided_interior.Add(std::fabs(p.radial_speed_one_sided_m_s * p.normal_r - fd.normal_speed_m_s) / std::fabs(fd.normal_speed_m_s), where);
        s.mass_jump_speed.Add(std::fabs(p.mass_jump_speed_m_s - fd.normal_speed_m_s) / std::fabs(fd.normal_speed_m_s), where);
        s.compression.Add(std::fabs(p.compression - fd.compression) / fd.compression, where);
        s.compression_far.Add(std::fabs(p.downstream_far_n.rho / p.upstream_far_n.rho - fd.compression) / fd.compression, where);
        s.obliquity.Add(std::fabs(p.obliquity_rad - fd.theta_Bn_rad) * kDeg, where);
        // The full jump with both pairs of fits, and the continuity of B_n.
        // Judged (item 33): the residual in the frame of the surface over the
        // larger flux, with both pairs of fits, and the continuity of B_n.
        s.jump_near.Add(p.frame_residual.worst, where);
        s.jump_far.Add(p.frame_residual_far.worst, where);
        s.normal_field.Add(Larger(p.residual.normal_field, p.residual_far.normal_field), where);
        s.jump.Add(Larger(Larger(p.frame_residual.worst, p.frame_residual_far.worst),
                          Larger(p.residual.normal_field, p.residual_far.normal_field)),
                   where);
        s.own_operands.Add(Larger(p.residual.worst_component, p.residual_far.worst_component), where);
        // Reported: the two quotients of the laboratory frame.
        s.jump_smaller_side.Add(Larger(p.residual.worst, p.residual_far.worst), where);
        s.jump_either_side.Add(Larger(p.residual.worst_either_side, p.residual_far.worst_either_side), where);
        for (int q = 0; q < Analysis::kJumpQuantities; ++q) {
          s.quantity[q].Add(Larger(p.frame_residual.normalized[q], p.frame_residual_far.normalized[q]), where);
          s.quantity_smaller_side[q].Add(Larger(p.residual.normalized[q], p.residual_far.normalized[q]), where);
          s.quantity_either_side[q].Add(Larger(p.residual.normalized_either_side[q], p.residual_far.normalized_either_side[q]), where);
        }
        if (!p.residual.symmetric_exact || !p.residual_far.symmetric_exact) ++s.symmetry_bad;
        if (p.admission.shock_class != Analysis::ShockClass::fast_shock) ++s.not_fast_shock;
        if (!p.ideal_available)
          ++s.no_ideal_root;
        else
          s.ideal_density.Add(std::fabs(p.ideal_downstream_n.rho - p.downstream_n.rho) / p.downstream_n.rho, where);
        s.layer_cells_sum += p.i_outer - p.i_inner + 1;
      }

      // The contact.
      const Analysis::ContactPoint& c = cuts[n].contact[j];
      ++s.contact_points;
      if (c.status != TrackStatus::resolved) {
        ++s.contact_unresolved;
        if (s.first_unresolved.empty()) s.first_unresolved = where() + ": contact " + Analysis::TrackStatusName(c.status);
      } else {
        s.contact_position.Add(std::fabs(c.radius_m - cd.radius_m) / cd.radius_m, where);
        if (!(c.radius_09_m < c.radius_m && c.radius_m < c.radius_01_m)) ++s.bracket_bad;
        const double scale = std::fabs(cd.normal_speed_m_s);
        const double surface = std::fabs(c.normal_speed_m_s - cd.normal_speed_m_s) / scale;
        const double material = std::fabs(c.material_normal_velocity_m_s - cd.sheath_normal_velocity_m_s) / scale;
        s.contact_surface_speed.Add(surface, where);
        s.contact_material_velocity.Add(material, where);
        s.contact_speed.Add(Larger(surface, material), where);
        // The exact radial distance between the 0.9 and the 0.1 value of the
        // tanh profile: 2 atanh(0.8) n_w h r_c / n_r.
        const double exact_width = 2.0 * std::atanh(0.8) * P.n_w * h * cd.radius_m / cd.normal_r;
        s.width_ratio_sum += c.mixing_width_m / exact_width;
      }
    }
  }
  s.elapsed_s = Since(t0);
  return s;
}

void PrintScores(const Scores& s) {
  const auto line = [](const char* name, const Worst& w, double gate) {
    std::cerr << "  " << name << ": " << Fmt(w.value);
    if (gate > 0.0) std::cerr << " (gate " << Fmt(gate) << ")";
    std::cerr << "  at " << w.where << '\n';
  };
  std::cerr << "[tracker] mesh " << s.mesh << ": " << s.front_points << " front points, " << s.front_unresolved << " unresolved; " << s.contact_points
            << " contact points, " << s.contact_unresolved << " unresolved; " << Fmt(s.elapsed_s) << " s\n";
  if (!s.first_unresolved.empty()) std::cerr << "  first unresolved: " << s.first_unresolved << '\n';
  line("position (worse of centre and midpoint), of the radius", s.position, kPositionGate);
  line("  centre", s.centre, 0.0);
  line("  pressure midpoint", s.midpoint, 0.0);
  line("  centre with detection width 2", s.other_width[0], 0.0);
  line("  centre with detection width 8", s.other_width[1], 0.0);
  line("normal, deg", s.normal, kNormalGate_deg);
  line("speed, relative", s.speed, kSpeedGate);
  line("  one-sided at interior cuts", s.one_sided_interior, 0.0);
  line("  from the mass jump", s.mass_jump_speed, 0.0);
  line("compression, relative (four-cell fits)", s.compression, kCompressionGate);
  line("  six-cell fits", s.compression_far, 0.0);
  line("obliquity, deg", s.obliquity, kObliquityGate_deg);
  line("jump residual (frame of the surface, larger flux) and normal field", s.jump, kJumpGate);
  line("  four-cell fits", s.jump_near, 0.0);
  line("  six-cell fits", s.jump_far, 0.0);
  line("  normal field", s.normal_field, 0.0);
  for (int q = 0; q < Analysis::kJumpQuantities; ++q) line((std::string("  ") + Analysis::JumpQuantityName(q)).c_str(), s.quantity[q], 0.0);
  line("  reported: laboratory frame, over the smaller of the two side scales", s.jump_smaller_side, 0.0);
  for (int q = 0; q < Analysis::kJumpQuantities; ++q)
    line((std::string("    ") + Analysis::JumpQuantityName(q)).c_str(), s.quantity_smaller_side[q], 0.0);
  line("  reported: laboratory frame, over the largest operand of either side", s.jump_either_side, 0.0);
  for (int q = 0; q < Analysis::kJumpQuantities; ++q)
    line((std::string("    ") + Analysis::JumpQuantityName(q)).c_str(), s.quantity_either_side[q], 0.0);
  line("  by the component's own operands (diagnostic)", s.own_operands, 0.0);
  line("  ideal root against the fitted downstream density", s.ideal_density, 0.0);
  line("contact position, of the radius", s.contact_position, kContactPositionGate);
  line("contact speed, of the surface speed", s.contact_speed, kContactSpeedGate);
  line("  surface speed", s.contact_surface_speed, 0.0);
  line("  material normal velocity", s.contact_material_velocity, 0.0);
  std::cerr << "  brackets out of order: " << s.bracket_bad << "; symmetry not exact: " << s.symmetry_bad << "; not classed fast shock: " << s.not_fast_shock
            << "; no ideal root: " << s.no_ideal_root << "; unresolved with width 2: " << s.other_width_unresolved[0] << ", with width 8: "
            << s.other_width_unresolved[1] << "; candidates: " << s.candidates << "; most ridges in a cut: " << s.most_ridges
            << "; reference quadrature error: " << Fmt(s.reference_error) << '\n';
}

// Returns false in a development run (no row written).
bool AccuracyRows(Rows& rows, int meshes) {
  const Ref::Parameters P;  // definition 10 is the default of R3
  std::vector<Scores> all;
  all.push_back(ScoreMesh(512, 128, P));
  PrintScores(all.back());
  if (meshes >= 2) {
    all.push_back(ScoreMesh(1024, 256, P));
    PrintScores(all.back());
  } else {
    std::cerr << "[development] one mesh only: no row is written\n";
    return false;
  }
  const auto merged = [&](Worst Scores::*member) {
    Worst w;
    for (const Scores& s : all) w.Merge(s.*member);
    return w;
  };
  const auto total = [&](long Scores::*member) {
    long n = 0;
    for (const Scores& s : all) n += s.*member;
    return n;
  };
  double elapsed = 0.0, reference_error = 0.0;
  for (const Scores& s : all) {
    elapsed += s.elapsed_s;
    reference_error = std::fmax(reference_error, s.reference_error);
  }
  const long front_unresolved = total(&Scores::front_unresolved), contact_unresolved = total(&Scores::contact_unresolved);
  const std::string fixture =
      "manufactured field of definition 10 on 512x128 and 1,024x256, 61 cuts at 60 s, every column of every cut at its centroid angle";
  const std::string front_note = fixture + "; front points not resolved: " + std::to_string(front_unresolved) + " of " +
                                 std::to_string(total(&Scores::front_points)) + (all[0].first_unresolved.empty() ? "" : " (first: " + all[0].first_unresolved + ")");
  const std::string contact_note = fixture + "; contact points not resolved: " + std::to_string(contact_unresolved) + " of " +
                                   std::to_string(total(&Scores::contact_points));
  // Per-mesh values of one measure, for the extra columns.
  const auto per_mesh = [&](Worst Scores::*member, Extra extra = {}) {
    for (const Scores& s : all) extra.insert(extra.begin() + (&s - &all[0]), {"worst_on_" + s.mesh, (s.*member).value});
    extra.push_back({"front_points_not_resolved", static_cast<double>(front_unresolved)});
    extra.push_back({"reference_quadrature_error", reference_error});
    return extra;
  };

  {
    const Worst w = merged(&Scores::position);
    rows.Judge("track.shock.position", front_unresolved == 0 && w.value <= kPositionGate, w.value, kPositionGate, "<=", "of the front radius", kOracle,
               front_note + "; the worse of the gradient-weighted centre and the pressure midpoint against the exact front radius", w.where, elapsed,
               per_mesh(&Scores::position, {{"centre_512x128", all[0].centre.value},
                                            {"centre_1024x256", all[1].centre.value},
                                            {"pressure_midpoint_512x128", all[0].midpoint.value},
                                            {"pressure_midpoint_1024x256", all[1].midpoint.value},
                                            {"centre_with_detection_width_2_512x128", all[0].other_width[0].value},
                                            {"centre_with_detection_width_8_512x128", all[0].other_width[1].value},
                                            {"centre_with_detection_width_2_1024x256", all[1].other_width[0].value},
                                            {"centre_with_detection_width_8_1024x256", all[1].other_width[1].value},
                                            {"points_not_resolved_with_width_2",
                                             static_cast<double>(all[0].other_width_unresolved[0] + all[1].other_width_unresolved[0])},
                                            {"points_not_resolved_with_width_8",
                                             static_cast<double>(all[0].other_width_unresolved[1] + all[1].other_width_unresolved[1])},
                                            {"mean_cells_in_the_layer_512x128", all[0].layer_cells_sum / std::max<long>(1, all[0].front_points)},
                                            {"mean_cells_in_the_layer_1024x256", all[1].layer_cells_sum / std::max<long>(1, all[1].front_points)},
                                            {"candidates_all_cuts", static_cast<double>(total(&Scores::candidates))}}));
  }
  {
    const Worst w = merged(&Scores::normal);
    rows.Judge("track.shock.normal", front_unresolved == 0 && w.value <= kNormalGate_deg, w.value, kNormalGate_deg, "<=", "degrees", kOracle,
               front_note + "; angle between the tracked and the exact unit normal", w.where, elapsed, per_mesh(&Scores::normal));
  }
  {
    const Worst w = merged(&Scores::speed);
    rows.Judge("track.shock.speed", front_unresolved == 0 && w.value <= kSpeedGate, w.value, kSpeedGate, "<=", "of the normal speed", kOracle,
               front_note + "; centred speed at the interior cuts and one-sided speed at the two end cuts against the exact normal speed", w.where,
               elapsed,
               per_mesh(&Scores::speed, {{"one_sided_at_interior_cuts_512x128", all[0].one_sided_interior.value},
                                         {"one_sided_at_interior_cuts_1024x256", all[1].one_sided_interior.value},
                                         {"from_the_mass_jump_512x128", all[0].mass_jump_speed.value},
                                         {"from_the_mass_jump_1024x256", all[1].mass_jump_speed.value}}));
  }
  {
    const Worst w = merged(&Scores::compression);
    rows.Judge("track.shock.compression", front_unresolved == 0 && w.value <= kCompressionGate, w.value, kCompressionGate, "<=", "of the compression",
               kOracle, front_note + "; density ratio of the four-cell fits at the tracked radius against the exact compression", w.where, elapsed,
               per_mesh(&Scores::compression,
                        {{"six_cell_fits_512x128", all[0].compression_far.value}, {"six_cell_fits_1024x256", all[1].compression_far.value}}));
  }
  {
    const Worst w = merged(&Scores::obliquity);
    rows.Judge("track.shock.obliquity", front_unresolved == 0 && w.value <= kObliquityGate_deg, w.value, kObliquityGate_deg, "<=", "degrees", kOracle,
               front_note + "; angle between the fitted upstream field and the tracked normal against the exact obliquity", w.where, elapsed,
               per_mesh(&Scores::obliquity));
  }
  {
    const Worst w = merged(&Scores::contact_position);
    const long bracket_bad = total(&Scores::bracket_bad);
    rows.Judge("track.contact.position", contact_unresolved == 0 && bracket_bad == 0 && w.value <= kContactPositionGate, w.value, kContactPositionGate,
               "<=", "of the contact radius", kOracle,
               contact_note + "; half-value crossing of the tag against the exact contact radius; crossings not bracketed by 0.9 inside and 0.1 "
                              "outside: " +
                   std::to_string(bracket_bad),
               w.where, elapsed,
               per_mesh(&Scores::contact_position,
                        {{"contact_points_not_resolved", static_cast<double>(contact_unresolved)},
                         {"mean_bracket_width_over_exact_512x128", all[0].width_ratio_sum / std::max<long>(1, all[0].contact_points)},
                         {"mean_bracket_width_over_exact_1024x256", all[1].width_ratio_sum / std::max<long>(1, all[1].contact_points)}}));
  }
  {
    const Worst w = merged(&Scores::contact_speed);
    rows.Judge("track.contact.speed", contact_unresolved == 0 && w.value <= kContactSpeedGate, w.value, kContactSpeedGate, "<=",
               "of the surface speed", kOracle,
               contact_note + "; the tracked surface speed against the exact one, and the tracked material normal velocity against the exact v.n; "
                              "R3's contact is not a material surface of its velocity field, so the two are compared apart (reading t)",
               w.where, elapsed,
               per_mesh(&Scores::contact_speed, {{"contact_points_not_resolved", static_cast<double>(contact_unresolved)},
                                                 {"surface_speed_512x128", all[0].contact_surface_speed.value},
                                                 {"surface_speed_1024x256", all[1].contact_surface_speed.value},
                                                 {"material_normal_velocity_512x128", all[0].contact_material_velocity.value},
                                                 {"material_normal_velocity_1024x256", all[1].contact_material_velocity.value}}));
  }
  {
    const Worst w = merged(&Scores::jump);
    const long symmetry_bad = total(&Scores::symmetry_bad);
    Extra extra = per_mesh(&Scores::jump);
    for (const Scores& s : all) {
      extra.push_back({"four_cell_fits_" + s.mesh, s.jump_near.value});
      extra.push_back({"six_cell_fits_" + s.mesh, s.jump_far.value});
      extra.push_back({"normal_field_" + s.mesh, s.normal_field.value});
      for (int q = 0; q < Analysis::kJumpQuantities; ++q) {
        std::string name = Analysis::JumpQuantityName(q);
        for (char& ch : name)
          if (ch == ' ') ch = '_';
        extra.push_back({name + "_" + s.mesh, s.quantity[q].value});
      }
      extra.push_back({"diagnostic_by_the_components_own_operands_" + s.mesh, s.own_operands.value});
      extra.push_back({"reported_laboratory_frame_over_the_smaller_of_the_two_side_scales_" + s.mesh, s.jump_smaller_side.value});
      extra.push_back({"reported_laboratory_frame_over_the_largest_operand_of_either_side_" + s.mesh, s.jump_either_side.value});
      extra.push_back({"ideal_root_against_fitted_downstream_density_" + s.mesh, s.ideal_density.value});
    }
    extra.push_back({"points_whose_symmetric_component_is_not_exactly_zero", static_cast<double>(symmetry_bad)});
    extra.push_back({"points_not_classed_fast_shock", static_cast<double>(total(&Scores::not_fast_shock))});
    extra.push_back({"points_without_an_ideal_root", static_cast<double>(total(&Scores::no_ideal_root))});
    rows.Judge("track.jump.conservation", front_unresolved == 0 && symmetry_bad == 0 && w.value <= kJumpGate, w.value, kJumpGate, "<=",
               "of the larger flux of the equation, in the frame of the surface",
               "identity: F'_2 - F'_1 = 0 in the frame of the surface and B_n continuous across the manufactured front (R3)",
               front_note + "; seven quantities with the tracked normal and speed, the four-cell and the six-cell fits; each residual over the "
                            "largest flux of its equation over its components and the two sides (item 33); normal field over the smaller field "
                            "strength; the two laboratory-frame quotients are in the extra columns; points whose azimuthal components are not "
                            "exactly zero: " +
                   std::to_string(symmetry_bad),
               w.where, elapsed, extra);
  }
  return true;
}

// ---------------------------------------------------------------------------
// track.jump.roots
// ---------------------------------------------------------------------------
Analysis::JumpState FromPlanar(const RefJump::PlanarPrimitiveSI& s, double Bn) {
  Analysis::JumpState q;
  q.rho = s.rho_kg_m3;
  q.p = s.p_Pa;
  q.vn = s.v_m_s[0];
  q.vt = s.v_m_s[1];
  q.vz = s.v_m_s[2];
  q.Bn = Bn;
  q.Bt = s.Bt_T[0];
  q.Bz = s.Bt_T[1];
  return q;
}

void RootsRow(Rows& rows) {
  const auto t0 = Clock::now();
  const Ref::Parameters P;
  const MeridianMesh mesh = SolarMesh(512, 128);
  Worst worst, density, pressure, velocity, field, compression;
  long points = 0, failed = 0;
  int most_iterations = 0;
  double reference_residual = 0.0;
  for (double t : {0.0, 1800.0, 3600.0})
    for (int j = 0; j < mesh.ntheta(); ++j) {
      const auto where = [&] { return "t = " + Fmt(t) + " s, column " + std::to_string(j) + " (theta " + Fmt(mesh.centroid_theta_rad(j) * kDeg) + " deg)"; };
      const Ref::FrontData fd = Ref::ComputeFrontData(P, mesh.centroid_theta_rad(j), t);
      reference_residual = std::fmax(reference_residual, fd.residuals.max_normalized);
      ++points;
      const auto root = Analysis::SolveFastJump(FromPlanar(fd.planar_upstream, fd.Bn_T), fd.normal_speed_m_s, P.gamma, P.mu0_H_m);
      if (!root.ok()) {
        ++failed;
        worst.Add(kNaN, [&] { return where() + ": " + root.error().Describe(); });
        continue;
      }
      const Analysis::JumpState& d = root.value().downstream;
      const Analysis::JumpState e = FromPlanar(fd.planar_downstream, fd.Bn_T);
      const double e_rho = std::fabs(d.rho - e.rho) / e.rho, e_p = std::fabs(d.p - e.p) / e.p;
      const double e_v = std::sqrt((d.vn - e.vn) * (d.vn - e.vn) + (d.vt - e.vt) * (d.vt - e.vt) + (d.vz - e.vz) * (d.vz - e.vz)) /
                         std::sqrt(e.vn * e.vn + e.vt * e.vt + e.vz * e.vz);
      const double e_B = std::sqrt((d.Bn - e.Bn) * (d.Bn - e.Bn) + (d.Bt - e.Bt) * (d.Bt - e.Bt) + (d.Bz - e.Bz) * (d.Bz - e.Bz)) /
                         std::sqrt(e.Bn * e.Bn + e.Bt * e.Bt + e.Bz * e.Bz);
      const double e_X = std::fabs(root.value().compression - fd.compression) / fd.compression;
      density.Add(e_rho, where);
      pressure.Add(e_p, where);
      velocity.Add(e_v, where);
      field.Add(e_B, where);
      compression.Add(e_X, where);
      worst.Add(Larger(Larger(e_rho, e_p), Larger(Larger(e_v, e_B), e_X)), where);
      most_iterations = std::max(most_iterations, root.value().iterations);
    }
  rows.Judge("track.jump.roots", failed == 0 && worst.value <= kRootGate, worst.value, kRootGate, "<=", "relative",
             "the fast-shock roots of reference/planar_jump, through R3's front data",
             "the tracker's own roots for the upstream state, normal and speed of R3's front at every column of 512x128 at 0, 1,800 and 3,600 s; "
             "density and pressure relative to themselves, velocity and field relative to their magnitudes; points without a root: " +
                 std::to_string(failed) + " of " + std::to_string(points),
             worst.where, Since(t0),
             {{"density", density.value},
              {"pressure", pressure.value},
              {"velocity", velocity.value},
              {"field", field.value},
              {"compression", compression.value},
              {"points", static_cast<double>(points)},
              {"most_bisection_steps", static_cast<double>(most_iterations)},
              {"jump_residual_of_the_reference_roots", reference_residual}});
}

// ---------------------------------------------------------------------------
// track.admission.classes
// ---------------------------------------------------------------------------
// A state in the plane of the problem, in the frame of the normal.
struct NormalState {
  double rho = 0.0, p = 0.0, vn = 0.0, vt = 0.0, Bn = 0.0, Bt = 0.0;
};
Analysis::JumpState ToJump(const NormalState& s) {
  Analysis::JumpState q;
  q.rho = s.rho;
  q.p = s.p;
  q.vn = s.vn;
  q.vt = s.vt;
  q.Bn = s.Bn;
  q.Bt = s.Bt;
  return q;
}
RefJump::PlanarPrimitiveSI ToReference(const NormalState& s) {
  RefJump::PlanarPrimitiveSI q;
  q.rho_kg_m3 = s.rho;
  q.p_Pa = s.p;
  q.v_m_s = {s.vn, s.vt, 0.0};
  q.Bt_T = {s.Bt, 0.0};
  return q;
}
// The five inequalities of section 13, evaluated here with the characteristic
// speeds of the reference package.
using Flags = std::array<bool, 5>;
Flags Inequalities(const NormalState& u, const NormalState& d, double V, double gamma, double mu0) {
  const double u1 = V - u.vn, u2 = V - d.vn;
  const double fast1 = RefJump::FastMagnetosonicSpeed(ToReference(u), u.Bn, gamma, mu0);
  const double fast2 = RefJump::FastMagnetosonicSpeed(ToReference(d), d.Bn, gamma, mu0);
  const double alfven2 = RefJump::NormalAlfvenSpeed(d.rho, d.Bn, mu0);
  const double X = d.rho / u.rho;
  return {u1 > fast1, fast2 > u2, u2 > alfven2, X > 1.0 && X < (gamma + 1.0) / (gamma - 1.0), std::log(d.p / u.p) - gamma * std::log(X) > 0.0};
}

void AdmissionRow(Rows& rows) {
  const auto t0 = Clock::now();
  const Ref::Parameters P;
  const double gamma = P.gamma, mu0 = P.mu0_H_m;
  // The admissible fast shock: R3's front at 30 degrees and 1,800 s.
  const Ref::FrontData fd = Ref::ComputeFrontData(P, 30.0 / kDeg, 1800.0);
  Require(fd.admissible_fast_shock, "the reference front is not an admissible fast shock");
  NormalState U, D;
  U.rho = fd.planar_upstream.rho_kg_m3;
  U.p = fd.planar_upstream.p_Pa;
  U.vn = fd.planar_upstream.v_m_s[0];
  U.vt = fd.planar_upstream.v_m_s[1];
  U.Bn = fd.Bn_T;
  U.Bt = fd.planar_upstream.Bt_T[0];
  D.rho = fd.planar_downstream.rho_kg_m3;
  D.p = fd.planar_downstream.p_Pa;
  D.vn = fd.planar_downstream.v_m_s[0];
  D.vt = fd.planar_downstream.v_m_s[1];
  D.Bn = fd.Bn_T;
  D.Bt = fd.planar_downstream.Bt_T[0];
  const double V = fd.normal_speed_m_s;
  const double u1 = V - U.vn, u2 = V - D.vn, X = D.rho / U.rho;
  const double fast1 = RefJump::FastMagnetosonicSpeed(ToReference(U), U.Bn, gamma, mu0);

  struct Case {
    std::string name;
    NormalState up, down;
    double speed = 0.0;
    Analysis::ShockClass expected = Analysis::ShockClass::fast_shock;
    int failing = -1;       // the one inequality that fails; -1: none
    bool limiting = false;  // a limiting case: only the class is judged
  };
  std::vector<Case> cases;
  cases.push_back({"admissible fast shock", U, D, V, Analysis::ShockClass::fast_shock, -1, false});
  {
    // Upstream not superfast: a hot upstream gas (sound speed 1.5 u1) and a
    // weak, entropy-raising downstream state.
    Case c{"upstream not superfast", U, D, V, Analysis::ShockClass::upstream_not_superfast, 0, false};
    c.up.p = U.rho * (1.5 * u1) * (1.5 * u1) / gamma;
    c.down.rho = 1.05 * U.rho;
    c.down.p = 2.0 * c.up.p;
    cases.push_back(c);
  }
  {
    // Downstream not subfast: a cold, slightly compressed gas that still
    // leaves at 0.9 u1.
    Case c{"downstream not subfast", U, D, V, Analysis::ShockClass::downstream_not_subfast, 1, false};
    c.down.rho = 1.5 * U.rho;
    c.down.p = 3.0 * U.p;
    c.down.vn = V - 0.9 * u1;
    c.down.vt = U.vt;
    c.down.Bt = U.Bt;
    cases.push_back(c);
  }
  {
    // Downstream not super-Alfvenic: the normal field of both states raised
    // until the downstream normal Alfven speed is 1.2 u2.
    Case c{"downstream not super-Alfvenic", U, D, V, Analysis::ShockClass::downstream_not_superalfvenic, 2, false};
    const double Bn = 1.2 * u2 * std::sqrt(mu0 * D.rho);
    c.up.Bn = c.down.Bn = Bn;
    cases.push_back(c);
  }
  {
    Case c{"compression above (gamma + 1)/(gamma - 1)", U, D, V, Analysis::ShockClass::compression_out_of_range, 3, false};
    c.down.rho = 4.5 * U.rho;
    cases.push_back(c);
  }
  {
    Case c{"compression below one", U, D, V, Analysis::ShockClass::compression_out_of_range, 3, false};
    c.down.rho = 0.9 * U.rho;
    cases.push_back(c);
  }
  {
    // Entropy not increasing: a shock at 1.3 times the upstream fast speed
    // with the base compression and a downstream pressure below the
    // isentropic value.
    Case c{"entropy not increasing", U, D, U.vn + 1.3 * fast1, Analysis::ShockClass::entropy_not_increasing, 4, false};
    c.down.rho = X * U.rho;
    c.down.p = 0.9 * U.p * std::pow(X, gamma);
    c.down.vn = c.speed - 1.3 * fast1 / X;
    c.down.vt = U.vt;
    c.down.Bt = U.Bt;
    cases.push_back(c);
  }
  // Limiting cases, reported apart.
  cases.push_back({"characteristic equality: u1 equal to the upstream fast speed", U, D, U.vn + fast1, Analysis::ShockClass::characteristic_equality, -1, true});
  {
    Case c{"switch-on: normal upstream field, transverse downstream field", U, D, V, Analysis::ShockClass::switch_on_limit, -1, true};
    c.up.Bt = 0.0;
    cases.push_back(c);
  }

  int wrong = 0, limiting_wrong = 0;
  std::string list, first_wrong;
  Extra extra;
  for (std::size_t k = 0; k < cases.size(); ++k) {
    const Case& c = cases[k];
    const Flags own = Inequalities(c.up, c.down, c.speed, gamma, mu0);
    const Analysis::Admission a = Analysis::ClassifyFastShock(ToJump(c.up), ToJump(c.down), c.speed, gamma, mu0, 1e-9);
    bool ok = a.shock_class == c.expected;
    if (!c.limiting) {
      // The construction must isolate its inequality, by this file's own evaluation.
      for (int q = 0; q < 5; ++q)
        Require(own[q] == (q != c.failing), "the constructed case '" + c.name + "' does not isolate its inequality (inequality " + std::to_string(q + 1) + ")");
      const Flags tracker = {a.upstream_superfast, a.downstream_subfast, a.downstream_superalfvenic, a.compression_in_range, a.entropy_increases};
      ok = ok && tracker == own && !a.characteristic_equality && !a.switch_on;
    }
    if (!ok) {
      ++wrong;
      if (c.limiting) ++limiting_wrong;
      if (first_wrong.empty()) first_wrong = c.name + ": classed " + Analysis::ShockClassName(a.shock_class);
    }
    list += (k ? "; " : "") + c.name + " -> " + Analysis::ShockClassName(a.shock_class);
    extra.push_back({"case_" + std::to_string(k + 1) + "_classified_as_constructed", ok ? 1.0 : 0.0});
    std::cerr << "[admission] " << c.name << ": " << Analysis::ShockClassName(a.shock_class) << (ok ? "" : "  (NOT as constructed)") << "; u1 "
              << Fmt(a.u1) << ", c_f1 " << Fmt(a.fast1) << ", u2 " << Fmt(a.u2) << ", c_f2 " << Fmt(a.fast2) << ", v_An2 " << Fmt(a.alfven_n2)
              << ", compression " << Fmt(a.compression) << ", entropy jump " << Fmt(a.entropy_jump) << '\n';
  }
  extra.push_back({"cases", static_cast<double>(cases.size())});
  extra.push_back({"limiting_cases_not_as_constructed", static_cast<double>(limiting_wrong)});
  rows.Judge("track.admission.classes", wrong == 0, wrong, 0.0, "<=", "cases not classified as constructed",
             "the inequalities of section 13, evaluated in the test with the characteristic speeds of reference/planar_jump",
             "one admissible fast shock from the reference roots (R3 at 30 degrees, 1,800 s), one pair of states for each inequality so that it alone "
             "fails, and two limiting cases reported apart: " +
                 list,
             first_wrong, Since(t0), extra);
}

// ---------------------------------------------------------------------------
// track.refused.*
// ---------------------------------------------------------------------------
void RefusedRows(Rows& rows) {
  const MeridianMesh mesh = SolarMesh(512, 128);
  const double h = Ref::LogarithmicStep(mesh.r_face_m());
  const int nt = mesh.ntheta();
  const auto column = [&](int j) { return "column " + std::to_string(j) + " (theta " + Fmt(mesh.centroid_theta_rad(j) * kDeg) + " deg)"; };

  // ---- a missing side, and a fit that would cross the contact ----------------------------
  {
    const auto t0 = Clock::now();
    double reference_error = 0.0;
    long near_edge = 0, far_from_edge = 0, between = 0, between_blocked = 0, wrong = 0;
    std::string first_wrong;
    const auto note_wrong = [&](const std::string& what) {
      ++wrong;
      if (first_wrong.empty()) first_wrong = what;
    };
    // The front near the outer boundary.
    Ref::Parameters P45;
    P45.R0_Rsun = 45.0;
    const Analysis::MeridianTracker tracker45 = Take(Analysis::MeridianTracker::Create(mesh, OptionsFor(P45)), "tracker");
    for (double t : {600.0, 1200.0, 1500.0}) {
      const Analysis::TrackedCut cut = Take(tracker45.Detect(FieldAt(mesh, P45, t, &reference_error)), "detection");
      for (int j = 0; j < nt; ++j) {
        const Analysis::ShockPoint& p = cut.front[j];
        // Whole cells between the exact front and the outer boundary.
        const double cells = std::log(mesh.r_face_m().back() / Ref::FrontRadius(P45, mesh.centroid_theta_rad(j), t)) / h;
        const bool resolved = p.status == TrackStatus::resolved;
        const std::string at = "R0 = 45 solar radii, t = " + Fmt(t) + " s, " + column(j) + ", " + Fmt(cells) + " cells outward of the front: ";
        if (cells < 5.0) {
          ++near_edge;
          if (resolved) note_wrong(at + "resolved");
          if (CarriesState(p)) note_wrong(at + "carries a state");
        } else if (cells > 30.0) {
          ++far_from_edge;
          if (!resolved) note_wrong(at + Analysis::TrackStatusName(p.status));
        } else {
          ++between;
          if (!resolved) {
            ++between_blocked;
            if (CarriesState(p)) note_wrong(at + "blocked but carries a state");
          }
        }
      }
    }
    Require(near_edge > 0 && far_from_edge > 0, "a class of the missing-side fixture is empty");
    // The contact five cells behind the front.
    Ref::Parameters P97;
    P97.f_c = 0.97;
    const Analysis::MeridianTracker tracker97 = Take(Analysis::MeridianTracker::Create(mesh, OptionsFor(P97)), "tracker");
    const Analysis::TrackedCut cut = Take(tracker97.Detect(FieldAt(mesh, P97, 1800.0, &reference_error)), "detection");
    long crossing_blocked = 0;
    for (int j = 0; j < nt; ++j) {
      const Analysis::ShockPoint& p = cut.front[j];
      const std::string at = "f_c = 0.97, t = 1800 s, " + column(j) + ": ";
      if (p.status == TrackStatus::crosses_layer)
        ++crossing_blocked;
      else
        note_wrong(at + Analysis::TrackStatusName(p.status));
      if (CarriesState(p)) note_wrong(at + "carries a state");
    }
    rows.Judge("track.refused.missing_side", wrong == 0, static_cast<double>(wrong), 0.0, "<=", "points not handled as constructed",
               "constructed cases on the manufactured field R3 (512x128)",
               "the front near the outer boundary (R0 = 45 solar radii at 600, 1,200 and 1,500 s): a column whose exact front has fewer than five "
               "cells outward of it must be blocked and carry no state, a column with more than thirty must be resolved; the contact about five "
               "cells behind the front (f_c = 0.97 at 1,800 s): every column must be blocked as crossing another layer and carry no state",
               first_wrong, Since(t0),
               {{"columns_with_fewer_than_five_cells", static_cast<double>(near_edge)},
                {"columns_with_more_than_thirty_cells", static_cast<double>(far_from_edge)},
                {"columns_between_not_judged", static_cast<double>(between)},
                {"columns_between_that_are_blocked", static_cast<double>(between_blocked)},
                {"columns_blocked_as_crossing_the_contact", static_cast<double>(crossing_blocked)},
                {"columns", static_cast<double>(nt)},
                {"reference_quadrature_error", reference_error}});
  }

  // ---- a folded front --------------------------------------------------------------------
  {
    const auto t0 = Clock::now();
    double reference_error = 0.0;
    Ref::Parameters P8;
    P8.kappa = 8.0;  // R3's default jump rule; no state is compared
    const double t = 1800.0;
    // The sheared field has no mirror symmetry about the axis or the equator.
    Analysis::TrackerOptions o = OptionsFor(P8);
    o.lower = o.upper = Analysis::AngularEdge::open;
    const Analysis::MeridianTracker tracker = Take(Analysis::MeridianTracker::Create(mesh, o), "tracker");
    const Analysis::TrackedCut cut = Take(tracker.Detect(FieldAt(mesh, P8, t, &reference_error)), "detection");
    long folded_exact = 0, flagged = 0, flagged_all = 0, wrong = 0, most_crossings = 0;
    std::string first_wrong;
    for (int j = 0; j < nt; ++j) {
      // Crossings of the exact front by the ray of the column: sign changes
      // of the level function at sixteen points per cell.
      const double theta = mesh.centroid_theta_rad(j);
      long crossings = 0;
      double previous = Ref::EvaluateFrontLevelSet(P8, mesh.r_face_m().front(), theta, t).G_m;
      for (int i = 0; i < mesh.nr(); ++i)
        for (int k = 1; k <= 16; ++k) {
          const double r = mesh.r_face_m()[i] + (mesh.r_face_m()[i + 1] - mesh.r_face_m()[i]) * (k / 16.0);
          const double G = Ref::EvaluateFrontLevelSet(P8, r, theta, t).G_m;
          if ((G > 0.0) != (previous > 0.0)) ++crossings;
          previous = G;
        }
      most_crossings = std::max(most_crossings, crossings);
      const Analysis::ShockPoint& p = cut.front[j];
      if (p.status == TrackStatus::folded) ++flagged_all;
      if (crossings > 1) {
        ++folded_exact;
        const bool ok = p.status == TrackStatus::folded && !CarriesState(p) && !std::isfinite(p.radius_m);
        if (ok)
          ++flagged;
        else {
          ++wrong;
          if (first_wrong.empty())
            first_wrong = column(j) + ", " + std::to_string(crossings) + " crossings: " + Analysis::TrackStatusName(p.status) +
                          (CarriesState(p) ? ", carries a state" : "");
        }
      }
    }
    Require(folded_exact > 0, "no ray crosses the manufactured front more than once");
    long folded_ridges = 0;
    for (bool f : cut.ridge_folded) folded_ridges += f ? 1 : 0;
    rows.Judge("track.refused.folded_front", wrong == 0, static_cast<double>(wrong), 0.0, "<=", "columns not flagged",
               "constructed case: R3 with kappa = 8 on 512x128 at 1,800 s; the crossings of each ray counted from R3's level function",
               "every column whose ray crosses the exact front more than once must be flagged folded and carry neither a radius nor a state; no "
               "state is compared",
               first_wrong, Since(t0),
               {{"columns_crossed_more_than_once", static_cast<double>(folded_exact)},
                {"of_these_flagged", static_cast<double>(flagged)},
                {"columns_flagged_folded_in_all", static_cast<double>(flagged_all)},
                {"most_crossings_of_one_ray", static_cast<double>(most_crossings)},
                {"ridges", static_cast<double>(cut.ridges)},
                {"folded_ridges", static_cast<double>(folded_ridges)},
                {"candidates", static_cast<double>(cut.candidates.size())},
                {"columns", static_cast<double>(nt)},
                {"reference_quadrature_error", reference_error}});
  }
}

// ---------------------------------------------------------------------------
// track.fault.*
// ---------------------------------------------------------------------------
// Columns of the middle cut that break the invariant of amendment 7: resolved,
// side identity kept, jump residual within 5% with both pairs of fits.  The
// residual is the one in the frame of the surface (item 33).
struct Broken {
  long any = 0, identity = 0, residual = 0, not_resolved = 0;
  double worst_residual = 0.0;
  // Reported: the same count with the two quotients of the laboratory frame.
  long residual_smaller_side = 0, residual_either_side = 0;
  double worst_smaller_side = 0.0, worst_either_side = 0.0;
};
Broken CountBroken(const MeridianMesh& mesh, const Ref::Parameters& P, const std::vector<Analysis::TrackerField>& fields, Analysis::TrackerFault fault) {
  Analysis::TrackerOptions o = OptionsFor(P);
  o.fault = fault;
  const Analysis::MeridianTracker tracker = Take(Analysis::MeridianTracker::Create(mesh, o), "tracker");
  std::vector<Analysis::TrackedCut> cuts;
  for (const Analysis::TrackerField& f : fields) cuts.push_back(Take(tracker.Detect(f), "detection"));
  Need(tracker.Complete(&cuts), "speeds and jump tests");
  Broken b;
  for (const Analysis::ShockPoint& p : cuts[cuts.size() / 2].front) {
    const bool resolved = p.status == TrackStatus::resolved;
    const double residual = p.jump_available ? Larger(p.frame_residual.worst, p.frame_residual_far.worst) : kNaN;
    const bool residual_ok = residual <= kJumpGate;
    const double smaller = p.jump_available ? Larger(p.residual.worst, p.residual_far.worst) : kNaN;
    const double either = p.jump_available ? Larger(p.residual.worst_either_side, p.residual_far.worst_either_side) : kNaN;
    if (!(smaller <= kJumpGate)) ++b.residual_smaller_side;
    if (!(either <= kJumpGate)) ++b.residual_either_side;
    if (!(smaller <= b.worst_smaller_side)) b.worst_smaller_side = smaller;
    if (!(either <= b.worst_either_side)) b.worst_either_side = either;
    if (!resolved) ++b.not_resolved;
    if (!p.side_identity) ++b.identity;
    if (!residual_ok) ++b.residual;
    if (!resolved || !p.side_identity || !residual_ok) ++b.any;
    if (!(residual <= b.worst_residual)) b.worst_residual = residual;
  }
  return b;
}

void FaultRows(Rows& rows) {
  const auto t0 = Clock::now();
  const Ref::Parameters P;
  const MeridianMesh mesh = SolarMesh(512, 128);
  std::vector<Analysis::TrackerField> fields;
  // Seven cuts, so that the middle one has its full centred time fit.
  for (int n = -3; n <= 3; ++n) fields.push_back(FieldAt(mesh, P, 1800.0 + kCadence_s * n, nullptr));
  const Broken clean = CountBroken(mesh, P, fields, Analysis::TrackerFault::none);
  const Broken through = CountBroken(mesh, P, fields, Analysis::TrackerFault::fit_through_jump);
  const Broken same = CountBroken(mesh, P, fields, Analysis::TrackerFault::same_plateau);
  const double elapsed = Since(t0);
  const std::string fixture = "default manufactured field on 512x128, seven cuts at 60 s from 1,620 to 1,980 s, the columns of the cut at 1,800 s; ";
  rows.Judge("track.fault.through_jump", through.any >= 1 && clean.any == 0, static_cast<double>(through.any), 1.0, ">=",
             "columns that break the invariant with the defect",
             "the invariant holds without the defect: every column resolved, side identity kept, jump residual in the frame of the surface "
             "within 5%",
             fixture + "defect: the fit sets start at the maximum of the layer; columns that break the invariant without the defect: " +
                 std::to_string(clean.any),
             "", elapsed,
             {{"columns", static_cast<double>(mesh.ntheta())},
              {"with_defect_side_identity_lost", static_cast<double>(through.identity)},
              {"with_defect_residual_above_5_percent", static_cast<double>(through.residual)},
              {"with_defect_worst_residual", through.worst_residual},
              {"without_defect_columns_breaking_the_invariant", static_cast<double>(clean.any)},
              {"without_defect_worst_residual", clean.worst_residual},
              {"reported_smaller_side_measure_with_defect_columns_above_5_percent", static_cast<double>(through.residual_smaller_side)},
              {"reported_smaller_side_measure_with_defect_worst", through.worst_smaller_side},
              {"reported_smaller_side_measure_without_defect_columns_above_5_percent", static_cast<double>(clean.residual_smaller_side)},
              {"reported_smaller_side_measure_without_defect_worst", clean.worst_smaller_side},
              {"reported_either_side_measure_with_defect_columns_above_5_percent", static_cast<double>(through.residual_either_side)},
              {"reported_either_side_measure_with_defect_worst", through.worst_either_side},
              {"reported_either_side_measure_without_defect_columns_above_5_percent", static_cast<double>(clean.residual_either_side)},
              {"reported_either_side_measure_without_defect_worst", clean.worst_either_side}});
  rows.Judge("track.fault.same_plateau", same.identity >= 1 && clean.identity == 0 && clean.any == 0, static_cast<double>(same.identity), 1.0, ">=",
             "columns that lose the side identity with the defect",
             "the invariant holds without the defect: every column resolved, side identity kept, jump residual in the frame of the surface "
             "within 5%",
             fixture + "defect: the downstream sets are taken on the upstream side, beyond the upstream sets; columns that break the invariant "
                       "without the defect: " +
                 std::to_string(clean.any),
             "", elapsed,
             {{"columns", static_cast<double>(mesh.ntheta())},
              {"with_defect_side_identity_lost", static_cast<double>(same.identity)},
              {"with_defect_not_resolved", static_cast<double>(same.not_resolved)},
              {"with_defect_residual_above_5_percent", static_cast<double>(same.residual)},
              {"without_defect_columns_breaking_the_invariant", static_cast<double>(clean.any)}});
}

}  // namespace

// ---------------------------------------------------------------------------
// The second reading of the front (DECISIONS.md item 40, part C; item 31,
// reading ae; item 41): a normal fitted over a fixed angle and the
// compression of the ideal jump for the far upstream fit and the tracked
// speed (amps_mhd/analysis/meridian_tracker.hpp, SECOND READING).
// ---------------------------------------------------------------------------
// The half-angle of the cap run (item 40, A1) [rad]: 2.109375 degrees, six
// column widths of 1,024x256.  Written out here and not taken from the solar
// pack: the test states what the rows were approved with.
const double kSecondHalfAngle_rad = 2.109375 * kPi / 180.0;

// The inclined fixture (item 40, part C): 13 cuts at 60 s; judged are the
// columns whose centroid angle is at most 80 degrees at the cuts whose
// centred fit in time has seven cuts, the fourth to the tenth.
const int kInclinedCuts = 13;
const int kInclinedFirstJudged = 3, kInclinedLastJudged = 9;
const double kInclinedLargestAngle_rad = 80.0 * kPi / 180.0;
// Cells of the construction check beside the half-width of the layer: 2 for
// the reach of the indicator, 2 margin, 4 quiet, 1 gap, 6 fit, 2 spare.
const long kInclinedStencilCells = 17;

const char* const kSecondOracle =
    "R3: the manufactured front (reference/manufactured), its exact normal, normal speed, compression and obliquity";

// The second reading on one mesh against R3, and the first reading on the
// same points (reported).  Errors: angles in degrees, the others relative.
struct SecondScores {
  std::string label;
  Worst normal, speed, compression, obliquity;                          // second reading (judged)
  Worst first_normal, first_speed, first_compression, first_obliquity;  // first reading (reported)
  long judged = 0, bad = 0;      // points judged; of them not resolved or without the second reading
  long points_min = std::numeric_limits<long>::max(), points_max = 0;  // columns in the second fit
  double steepest_deg = 0.0;     // largest angle between R3's normal and the radial direction, judged points
  double compression_min = std::numeric_limits<double>::infinity(), compression_max = 0.0;  // R3's, judged points
  double reference_error = 0.0, fields_s = 0.0, elapsed_s = 0.0;
  std::string first_bad;
};

// Applies the tracker with the second reading to `cut_count` cuts at 60 s of
// the manufactured field P on one mesh and compares the points (column j,
// cut n) for which `judged(theta_j, n)` holds.
template <class Judged>
SecondScores ScoreSecond(int nr, int ntheta, const Ref::Parameters& P, int cut_count, const Judged& judged, const std::string& label) {
  const auto t0 = Clock::now();
  const MeridianMesh mesh = SolarMesh(nr, ntheta);
  Analysis::TrackerOptions options = OptionsFor(P);
  options.surface_fit_half_angle_rad = kSecondHalfAngle_rad;
  const Analysis::MeridianTracker tracker = Take(Analysis::MeridianTracker::Create(mesh, options), "tracker with the second reading");
  SecondScores s;
  s.label = label;
  std::vector<Analysis::TrackedCut> cuts;
  for (int n = 0; n < cut_count; ++n) {
    const auto f0 = Clock::now();
    const Analysis::TrackerField field = FieldAt(mesh, P, kCadence_s * n, &s.reference_error);
    s.fields_s += Since(f0);
    cuts.push_back(Take(tracker.Detect(field), "detection"));
  }
  Need(tracker.Complete(&cuts), "speeds and the second reading");
  const auto angle_deg = [](double a_r, double a_theta, double b_r, double b_theta) {
    return std::fabs(std::atan2(a_r * b_theta - a_theta * b_r, a_r * b_r + a_theta * b_theta)) * kDeg;
  };
  for (int n = 0; n < cut_count; ++n) {
    const double t = cuts[n].time_s;
    for (int j = 0; j < ntheta; ++j) {
      const double theta = mesh.centroid_theta_rad(j);
      if (!judged(theta, n)) continue;
      const auto where = [&] {
        return s.label + ", t = " + Fmt(t) + " s, column " + std::to_string(j) + " (theta " + Fmt(theta * kDeg) + " deg)";
      };
      const Ref::FrontData fd = Ref::ComputeFrontData(P, theta, t);
      const Analysis::ShockPoint& p = cuts[n].front[j];
      ++s.judged;
      s.steepest_deg = std::fmax(s.steepest_deg, std::atan2(std::fabs(fd.normal_theta), fd.normal_r) * kDeg);
      s.compression_min = std::fmin(s.compression_min, fd.compression);
      s.compression_max = std::fmax(s.compression_max, fd.compression);
      const bool second = p.second == Analysis::SecondReading::ok && std::isfinite(p.normal2_r) && std::isfinite(p.normal2_theta) &&
                          std::isfinite(p.normal_speed2_m_s) && std::isfinite(p.compression_jump) && std::isfinite(p.obliquity2_rad);
      if (p.status != TrackStatus::resolved || !p.jump_available || !second) {
        ++s.bad;
        if (s.first_bad.empty())
          s.first_bad = where() + ": front " + Analysis::TrackStatusName(p.status) + ", second reading " + Analysis::SecondReadingName(p.second);
        continue;
      }
      s.points_min = std::min<long>(s.points_min, p.normal2_points);
      s.points_max = std::max<long>(s.points_max, p.normal2_points);
      const double speed_scale = std::fabs(fd.normal_speed_m_s);
      s.normal.Add(angle_deg(p.normal2_r, p.normal2_theta, fd.normal_r, fd.normal_theta), where);
      s.speed.Add(std::fabs(p.normal_speed2_m_s - fd.normal_speed_m_s) / speed_scale, where);
      s.compression.Add(std::fabs(p.compression_jump - fd.compression) / fd.compression, where);
      s.obliquity.Add(std::fabs(p.obliquity2_rad - fd.theta_Bn_rad) * kDeg, where);
      s.first_normal.Add(angle_deg(p.normal_r, p.normal_theta, fd.normal_r, fd.normal_theta), where);
      s.first_speed.Add(std::fabs(p.normal_speed_m_s - fd.normal_speed_m_s) / speed_scale, where);
      s.first_compression.Add(std::fabs(p.compression - fd.compression) / fd.compression, where);
      s.first_obliquity.Add(std::fabs(p.obliquity_rad - fd.theta_Bn_rad) * kDeg, where);
    }
  }
  s.elapsed_s = Since(t0);
  std::cerr << "[second reading] " << s.label << ": judged " << s.judged << ", not resolved or without the second reading " << s.bad
            << "; normal " << Fmt(s.normal.value) << " deg, speed " << Fmt(s.speed.value) << ", compression " << Fmt(s.compression.value)
            << ", obliquity " << Fmt(s.obliquity.value) << " deg; first reading: " << Fmt(s.first_normal.value) << " deg, "
            << Fmt(s.first_speed.value) << ", " << Fmt(s.first_compression.value) << ", " << Fmt(s.first_obliquity.value)
            << " deg; columns in the second fit " << s.points_min << " to " << s.points_max << "; fields " << Fmt(s.fields_s) << " s of "
            << Fmt(s.elapsed_s) << " s\n";
  return s;
}

// The four rows of a fixture under `prefix` ("track.r2." or
// "track.r2.inclined.") from the scores of its meshes.
void SecondJudge(Rows& rows, const std::string& prefix, const std::vector<SecondScores>& all, const std::string& fixture) {
  long judged = 0, bad = 0;
  double elapsed = 0.0, reference_error = 0.0, steepest = 0.0;
  double x_min = std::numeric_limits<double>::infinity(), x_max = 0.0;
  std::string first_bad;
  for (const SecondScores& s : all) {
    judged += s.judged;
    bad += s.bad;
    elapsed += s.elapsed_s;
    reference_error = std::fmax(reference_error, s.reference_error);
    steepest = std::fmax(steepest, s.steepest_deg);
    x_min = std::fmin(x_min, s.compression_min);
    x_max = std::fmax(x_max, s.compression_max);
    if (first_bad.empty()) first_bad = s.first_bad;
  }
  const std::string note = fixture + "; points judged: " + std::to_string(judged) + "; of them not resolved or without the second reading: " +
                           std::to_string(bad) + (first_bad.empty() ? "" : " (first: " + first_bad + ")");
  struct Measure {
    const char* name;
    Worst SecondScores::*second;
    Worst SecondScores::*first;
    double gate;
    const char* unit;
    const char* what;
  };
  const Measure measures[] = {
      {"normal", &SecondScores::normal, &SecondScores::first_normal, kNormalGate_deg, "degrees",
       "angle between the normal fitted over the fixed half-angle and the exact unit normal"},
      {"speed", &SecondScores::speed, &SecondScores::first_speed, kSpeedGate, "of the normal speed",
       "the tracked rate dr_s/dt times the radial part of the second normal against the exact normal speed"},
      {"compression", &SecondScores::compression, &SecondScores::first_compression, kCompressionGate, "of the compression",
       "compression of the ideal fast jump for the far upstream fit (item 41), the second normal and the second speed against the exact "
       "compression; not a measurement of the state behind the front"},
      {"obliquity", &SecondScores::obliquity, &SecondScores::first_obliquity, kObliquityGate_deg, "degrees",
       "angle between the field of the far upstream fit (item 41) and the second normal against the exact obliquity"}};
  for (const Measure& m : measures) {
    Worst w;
    for (const SecondScores& s : all) w.Merge(s.*(m.second));
    Extra extra;
    for (const SecondScores& s : all) extra.push_back({"worst_on_" + s.label, (s.*(m.second)).value});
    for (const SecondScores& s : all) extra.push_back({"first_reading_on_" + s.label, (s.*(m.first)).value});
    extra.push_back({"points_judged", static_cast<double>(judged)});
    extra.push_back({"points_not_resolved_or_without_the_second_reading", static_cast<double>(bad)});
    extra.push_back({"half_angle_deg", kSecondHalfAngle_rad * kDeg});
    extra.push_back({"largest_angle_of_the_exact_normal_from_radial_deg", steepest});
    extra.push_back({"smallest_exact_compression", x_min});
    extra.push_back({"largest_exact_compression", x_max});
    extra.push_back({"reference_quadrature_error", reference_error});
    // Without a judged point, or with a missing one, the criterion is not met.
    const bool pass = judged > 0 && bad == 0 && w.count > 0 && w.value <= m.gate;
    rows.Judge(prefix + m.name, pass, w.count > 0 ? w.value : kNaN, m.gate, "<=", m.unit, kSecondOracle, note + "; " + m.what, w.where, elapsed,
               extra);
  }
}

// track.r2.normal, .speed, .compression, .obliquity: the fixture of the
// accuracy rows with the second reading.
void SecondRows(Rows& rows) {
  const Ref::Parameters P;  // definition 10 is the default of R3
  const auto every = [](double, int) { return true; };
  std::vector<SecondScores> all;
  all.push_back(ScoreSecond(512, 128, P, kCuts, every, "512x128"));
  all.push_back(ScoreSecond(1024, 256, P, kCuts, every, "1024x256"));
  SecondJudge(rows, "track.r2.", all,
              "manufactured field of definition 10 on 512x128 and 1,024x256, 61 cuts at 60 s, every column of every cut at its centroid "
              "angle, the tracker with the half-angle 2.109375 degrees (item 40)");
}

// The parameters of the inclined fixture (item 40, part C) with the
// smearing half-width n_w [cells].
Ref::Parameters InclinedParameters(double n_w) {
  Ref::Parameters P;
  P.A = 0.75;
  P.R0_Rsun = 16.0;
  P.V_m_s = 4.0e6;
  P.f_c = 0.6;
  P.n_w = n_w;
  return P;
}

// The construction check of the inclined fixture on one mesh (reading ae),
// from R3's exact surfaces alone.  Returns the reason why the fixture cannot
// be used, or an empty string.
std::string InclinedConstruction(int nr, int ntheta, const Ref::Parameters& P, const std::string& label) {
  const MeridianMesh mesh = SolarMesh(nr, ntheta);
  const std::vector<double>& face = mesh.r_face_m();
  const auto cell_of = [&](double r) -> long {  // the cell that holds r; -1 inside the inner boundary, nr beyond the outer one
    if (r < face.front()) return -1;
    if (r >= face.back()) return nr;
    return static_cast<long>(std::upper_bound(face.begin(), face.end(), r) - face.begin()) - 1;
  };
  for (int n = 0; n < kInclinedCuts; ++n) {
    const double t = kCadence_s * n;
    for (int j = 0; j < ntheta; ++j) {
      const double theta = mesh.centroid_theta_rad(j);
      const std::string where = label + ", t = " + Fmt(t) + " s, column " + std::to_string(j) + " (theta " + Fmt(theta * kDeg) + " deg)";
      Ref::FrontData fd;
      Ref::ContactData cd;
      try {
        // R3 must accept every front point of every column: a fast shock exists there.
        fd = Ref::ComputeFrontData(P, theta, t);
        cd = Ref::ComputeContactData(P, theta, t);
      } catch (const std::exception& e) {
        return where + ": R3 refuses the front point: " + e.what();
      }
      if (theta > kInclinedLargestAngle_rad) continue;
      if (!(fd.normal_r > 0.0)) return where + ": the exact normal has no outward radial part";
      const long layer = static_cast<long>(std::ceil(3.0 * P.n_w / fd.normal_r));  // half-width of the layer along the column [cells]
      const long need = layer + kInclinedStencilCells;
      const long i_front = cell_of(fd.radius_m), i_contact = cell_of(cd.radius_m);
      if (i_front - need < 0 || i_front + need > nr - 1)
        return where + ": the exact front lies in cell " + std::to_string(i_front) + " of " + std::to_string(nr) + " and needs " +
               std::to_string(need) + " cells on each side";
      if (i_contact >= 0 && !(i_front - i_contact > 2 * layer + kInclinedStencilCells))
        return where + ": the exact contact lies " + std::to_string(i_front - i_contact) + " cells behind the front, which needs more than " +
               std::to_string(2 * layer + kInclinedStencilCells);
    }
  }
  return std::string();
}

// track.r2.inclined.*: R3 with a front that lies up to 56 degrees from the
// radial direction, two smearing widths, three meshes.  With
// `construction_only` the fields are built and timed, the tracker is not
// applied and no row is written (development).
bool InclinedRows(Rows& rows, bool construction_only) {
  struct MeshSize {
    int nr, ntheta;
  };
  const MeshSize meshes[] = {{512, 128}, {1024, 256}, {2048, 512}};
  struct Width {
    double n_w;
    const char* name;
  };
  const Width widths[] = {{1.5, "nw15"}, {3.0, "nw30"}};
  const std::string fixture =
      "manufactured field with A = 0.75, R0 = 16 solar radii, V = 4.0e6 m/s, f_c = 0.6 and the smearing half-widths 1.5 and 3 cells on "
      "512x128, 1,024x256 and 2,048x512; 13 cuts at 60 s; judged: the columns whose centroid angle is at most 80 degrees at the fourth to the "
      "tenth cut, each at its centroid angle; the tracker with the half-angle 2.109375 degrees (item 40)";
  static const char* const kNames[] = {"track.r2.inclined.normal", "track.r2.inclined.speed", "track.r2.inclined.compression",
                                       "track.r2.inclined.obliquity"};
  // The construction is checked on every mesh and width before the tracker
  // sees any field.
  for (const MeshSize& m : meshes)
    for (const Width& w : widths) {
      const std::string label = std::to_string(m.nr) + "x" + std::to_string(m.ntheta) + "." + w.name;
      const std::string refused = InclinedConstruction(m.nr, m.ntheta, InclinedParameters(w.n_w), label);
      if (!refused.empty()) {
        std::cerr << "[inclined fixture] not usable: " << refused << '\n';
        if (!construction_only)
          for (const char* name : kNames)
            rows.Error(name, "the inclined fixture of DECISIONS.md item 40 cannot be constructed as approved, and the tracker was not applied: " +
                                 refused);
        return false;
      }
    }
  std::cerr << "[inclined fixture] the construction check holds on every mesh and width\n";
  if (construction_only) {
    for (const MeshSize& m : meshes) {
      const MeridianMesh mesh = SolarMesh(m.nr, m.ntheta);
      const auto t0 = Clock::now();
      double error = 0.0;
      (void)FieldAt(mesh, InclinedParameters(3.0), kCadence_s * 6, &error);
      std::cerr << "[inclined fixture] one field on " << Label(mesh) << ": " << Fmt(Since(t0)) << " s, quadrature error " << Fmt(error) << '\n';
    }
    return false;
  }
  const auto judged = [](double theta, int n) {
    return theta <= kInclinedLargestAngle_rad && n >= kInclinedFirstJudged && n <= kInclinedLastJudged;
  };
  std::vector<SecondScores> all;
  for (const MeshSize& m : meshes)
    for (const Width& w : widths)
      all.push_back(ScoreSecond(m.nr, m.ntheta, InclinedParameters(w.n_w), kInclinedCuts, judged,
                                std::to_string(m.nr) + "x" + std::to_string(m.ntheta) + "." + w.name));
  SecondJudge(rows, "track.r2.inclined.", all, fixture);
  // track.r2.first.* (no vote): the first reading on the same judged points.
  struct First {
    const char* name;
    Worst SecondScores::*value;
    const char* unit;
    const char* what;
  };
  const First firsts[] = {
      {"normal", &SecondScores::first_normal, "degrees", "angle between the normal fitted over six columns and the exact unit normal"},
      {"speed", &SecondScores::first_speed, "of the normal speed", "the normal speed of the first reading against the exact one"},
      {"compression", &SecondScores::first_compression, "of the compression",
       "density ratio of the four-cell fits against the exact compression; R3's state behind the front is constant along a ray, so this "
       "does not show what a falling state behind a captured front does to the fit"},
      {"obliquity", &SecondScores::first_obliquity, "degrees", "the obliquity with the first normal against the exact one"}};
  for (const SecondScores& s : all)
    for (const First& f : firsts)
      rows.Diagnostic(std::string("track.r2.first.") + f.name + "." + s.label, (s.*(f.value)).count > 0 ? (s.*(f.value)).value : kNaN, f.unit,
                      std::string("the first reading on the judged points of the inclined fixture of item 40: ") + f.what + "; " +
                          (s.*(f.value)).where,
                      s.elapsed_s,
                      {{"points_judged", static_cast<double>(s.judged)},
                       {"points_not_resolved_or_without_the_second_reading", static_cast<double>(s.bad)}});
  return true;
}

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only", "development-meshes", "construction-only"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const std::string only = args.value().get("only");
  const std::string dev = args.value().get("development-meshes");
  if (!dev.empty() && (dev != "1" || only != "accuracy")) {
    std::cerr << "--development-meshes takes 1 and belongs to --only accuracy\n";
    return 2;
  }
  auto ctx = RunContext::Open(args.value().get("group-dir"), args.value().get("group"), args.value().get("test-name", "tracker"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  const auto want = [&](const char* family) { return only.empty() || only == family; };
  Rows rows;
  rows.ctx = &ctx.value();
  if (!args.value().get("construction-only").empty()) {
    // Development: the construction check of the inclined fixture and the
    // time of one field on each mesh; the tracker is not applied, no row.
    if (args.value().get("construction-only") != "1" || only != "inclined") {
      std::cerr << "--construction-only takes 1 and belongs to --only inclined\n";
      return 2;
    }
    try {
      InclinedRows(rows, true);
    } catch (const std::exception& e) {
      std::cerr << "[development] " << e.what() << '\n';
      return 2;
    }
    return 3;
  }
  if (!dev.empty()) {
    // Development: one mesh, the numbers on standard error, no row.
    try {
      AccuracyRows(rows, 1);
    } catch (const std::exception& e) {
      std::cerr << "[development] " << e.what() << '\n';
      return 2;
    }
    return 3;
  }
  if (want("accuracy"))
    RunFamily(rows,
              {"track.shock.position", "track.shock.normal", "track.shock.speed", "track.shock.compression", "track.shock.obliquity",
               "track.contact.position", "track.contact.speed", "track.jump.conservation"},
              [&] { AccuracyRows(rows, 2); });
  if (want("roots")) RunFamily(rows, {"track.jump.roots"}, [&] { RootsRow(rows); });
  if (want("admission")) RunFamily(rows, {"track.admission.classes"}, [&] { AdmissionRow(rows); });
  if (want("refused")) RunFamily(rows, {"track.refused.missing_side", "track.refused.folded_front"}, [&] { RefusedRows(rows); });
  if (want("fault")) RunFamily(rows, {"track.fault.through_jump", "track.fault.same_plateau"}, [&] { FaultRows(rows); });
  // The second reading (DECISIONS.md item 40, part C).
  if (want("second"))
    RunFamily(rows, {"track.r2.normal", "track.r2.speed", "track.r2.compression", "track.r2.obliquity"}, [&] { SecondRows(rows); });
  if (want("inclined"))
    RunFamily(rows,
              {"track.r2.inclined.normal", "track.r2.inclined.speed", "track.r2.inclined.compression", "track.r2.inclined.obliquity"},
              [&] { InclinedRows(rows, false); });
  return rows.not_pass ? 1 : 0;
}
