// src/meridian_series.cpp -- see amps_mhd/meridian_series.hpp.
#include "amps_mhd/meridian_series.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <utility>

#include "amps_mhd/meridian_induction.hpp"
#include "amps_mhd/schema.hpp"
#include "amps_mhd/writer.hpp"

namespace AMPS::MHD {

namespace {

constexpr char kOperation[] = "MeridianSeriesRecorder";

Error Fail(Code code, const std::string& what) { return MakeError(code, kOperation, what); }

// ---------------------------------------------------------------------------
// Numbers in tables
// ---------------------------------------------------------------------------
// Canonical text of a binary64 (the archive codec's 17 significant digits);
// `NaN` for a number that does not exist and `Inf`/`-Inf` for an overflowed
// quotient.  Used in the surface tables only.
std::string TableNumber(double x) {
  if (std::isnan(x)) return "NaN";
  if (std::isinf(x)) return x > 0.0 ? "Inf" : "-Inf";
  return Archive::FormatF64(x).value();
}

const double kNaN = std::numeric_limits<double>::quiet_NaN();

// ---------------------------------------------------------------------------
// The ledger table
// ---------------------------------------------------------------------------
constexpr int kFixedQuantities = 6;
constexpr const char* kQuantityName[kFixedQuantities] = {"mass", "pr", "ptheta", "lz", "etot", "flux_phi"};
constexpr const char* kQuantityUnit[kFixedQuantities] = {"kg", "kg.m/s", "kg.m/s", "kg.m2/s", "J", "Wb"};
constexpr const char* kSideTerm[4] = {"inflow_inner", "inflow_outer", "inflow_lower", "inflow_upper"};

// Line `q` of a ledger in the order of MeridianBoundaryTotals: the six fixed
// quantities, then the tags.
const MeridianLedgerLine& Line(const MeridianLedger& ledger, int q) {
  switch (q) {
    case 0: return ledger.mass;
    case 1: return ledger.pr;
    case 2: return ledger.ptheta;
    case 3: return ledger.lz;
    case 4: return ledger.etot;
    case 5: return ledger.flux_phi;
    default: return ledger.tag[static_cast<std::size_t>(q - kFixedQuantities)];
  }
}

// The solver's cumulative books at one cut.
struct Books {
  double time_s = 0.0;
  MeridianLedger effective, raw, sector;
  bool has_sector = false;
  MeridianBoundaryTotals totals;
  double max_imbalance = 0.0, max_drift = 0.0;  // largest after any step so far
};

Result<Books> ReadBooks(const MeridianSolver& solver) {
  Books b;
  b.time_s = solver.time_s();
  b.effective = solver.Ledger();
  b.raw = solver.RawLedger();
  b.has_sector = solver.options().sector_cells > 0;
  if (b.has_sector) {
    Result<MeridianLedger> sector = solver.SectorLedger();
    if (!sector.ok()) return sector.error();
    b.sector = sector.value();
  }
  b.totals = solver.BoundaryTotals();
  b.max_imbalance = solver.counters().max_flux_imbalance;
  b.max_drift = solver.counters().max_flux_drift;
  return b;
}

// Builds ledger.tsv of the interval from `from` to `to` (the same books
// twice for cut 0).  Code::nonphysical when a value is not finite.
class LedgerText {
 public:
  LedgerText(double t_start_s, double t_finish_s) {
    text_ = "revision\tledger\tregion\tquantity\tunit\tt_start_s\tt_finish_s\tterm\tvalue\n";
    Result<std::string> a = Archive::FormatF64(t_start_s), b = Archive::FormatF64(t_finish_s);
    if (!a.ok() || !b.ok()) {
      ok_ = false;
      bad_ = "an interval time";
      return;
    }
    times_ = a.value() + "\t" + b.value();
  }
  void Row(const char* ledger, const char* region, const std::string& quantity, const char* unit, const char* term,
           double value) {
    if (!ok_) return;
    Result<std::string> v = Archive::FormatF64(value);
    if (!v.ok()) {
      ok_ = false;
      bad_ = std::string(ledger) + " " + region + " " + quantity + " " + term;
      return;
    }
    text_ += kLedgerRevision;
    for (const std::string& field : {std::string(ledger), std::string(region), quantity, std::string(unit), times_,
                                     std::string(term), v.value()}) {
      text_ += '\t';
      text_ += field;
    }
    text_ += '\n';
  }
  Result<std::string> Take() {
    if (!ok_) return Fail(Code::nonphysical, "the ledger value '" + bad_ + "' is not finite");
    return std::move(text_);
  }

 private:
  std::string text_, times_, bad_;
  bool ok_ = true;
};

Result<std::string> LedgerTable(const Books& from, const Books& to, int tags) {
  LedgerText out(from.time_s, to.time_s);
  const int quantities = kFixedQuantities + tags;
  for (int q = 0; q < quantities; ++q) {
    const bool is_tag = q >= kFixedQuantities;
    const std::string name = is_tag ? "tag_" + std::to_string(q - kFixedQuantities) : std::string(kQuantityName[q]);
    const char* unit = is_tag ? "kg" : kQuantityUnit[q];
    // Domain, effective and raw (a tag has no raw form).
    for (int form = 0; form < (is_tag ? 1 : 2); ++form) {
      const char* ledger = form == 0 ? "effective" : "raw";
      const MeridianLedgerLine& a = Line(form == 0 ? from.effective : from.raw, q);
      const MeridianLedgerLine& b = Line(form == 0 ? to.effective : to.raw, q);
      const auto& side_a = form == 0 ? from.totals.effective : from.totals.raw;
      const auto& side_b = form == 0 ? to.totals.effective : to.totals.raw;
      out.Row(ledger, "domain", name, unit, "start", a.current);
      out.Row(ledger, "domain", name, unit, "finish", b.current);
      double inflow_sum = 0.0;
      for (int side = 0; side < 4; ++side) {
        const double inflow = side_b[static_cast<std::size_t>(side)][static_cast<std::size_t>(q)] -
                              side_a[static_cast<std::size_t>(side)][static_cast<std::size_t>(q)];
        out.Row(ledger, "domain", name, unit, kSideTerm[side], inflow);
        inflow_sum += inflow;
      }
      const double source = b.source - a.source, equilibrium = b.equilibrium - a.equilibrium;
      out.Row(ledger, "domain", name, unit, "source", source);
      out.Row(ledger, "domain", name, unit, "equilibrium", equilibrium);
      out.Row(ledger, "domain", name, unit, "residual", b.current - a.current - inflow_sum - source - equilibrium);
      out.Row(ledger, "domain", name, unit, "cumulative_residual", b.residual);
      out.Row(ledger, "domain", name, unit, "cumulative_scale", b.scale);
    }
    // The fixed sector: one boundary term (its internal face included).
    if (to.has_sector) {
      const MeridianLedgerLine& a = Line(from.sector, q);
      const MeridianLedgerLine& b = Line(to.sector, q);
      const double boundary = b.boundary - a.boundary, source = b.source - a.source;
      const double equilibrium = b.equilibrium - a.equilibrium;
      out.Row("effective", "sector", name, unit, "start", a.current);
      out.Row("effective", "sector", name, unit, "finish", b.current);
      out.Row("effective", "sector", name, unit, "boundary", boundary);
      out.Row("effective", "sector", name, unit, "source", source);
      out.Row("effective", "sector", name, unit, "equilibrium", equilibrium);
      out.Row("effective", "sector", name, unit, "residual", b.current - a.current - boundary - source - equilibrium);
      out.Row("effective", "sector", name, unit, "cumulative_residual", b.residual);
      out.Row("effective", "sector", name, unit, "cumulative_scale", b.scale);
    }
  }
  out.Row("effective", "domain", "heating", "J", "booked", to.totals.heating_J - from.totals.heating_J);
  out.Row("effective", "domain", "magnetic_flux_imbalance", "1", "max_relative", to.max_imbalance);
  out.Row("effective", "domain", "magnetic_flux_imbalance", "1", "max_drift", to.max_drift);
  return out.Take();
}

// ---------------------------------------------------------------------------
// The surface tables
// ---------------------------------------------------------------------------
constexpr char kSurfacesHeader[] =
    "revision\tordinal\tt_s\ttrack_id\tparent_ids\ttype\tbranch\tcolumn\ttheta_rad\ttheta_lo_rad\ttheta_hi_rad\tvalid\treason"
    "\tradius_m\tpressure_midpoint_m\tnormal_r\tnormal_theta\tradial_speed_m_s\tnormal_speed_m_s\tspeed_fit\tspeed_cuts"
    "\tclassification\tcompression\tobliquity_rad\tmass_jump_speed_m_s\tlayer_inner_m\tlayer_outer_m\twidth_m"
    "\tfit_variation_upstream\tfit_variation_downstream\tjump_residual\tjump_residual_quantity\tjump_residual_either_side"
    "\tjump_residual_surface_frame\tjump_residual_far\tmaterial_normal_velocity_m_s"
    // The second reading of the front (DECISIONS.md items 40 and 41; meridian_tracker.hpp,
    // SECOND READING), appended on 24 December 2026.  Every column before
    // these keeps its name, its place and its value.
    "\tnormal2_r\tnormal2_theta\tnormal2_points\tnormal_speed2_m_s\tobliquity2_rad\tcompression_jump\tsecond_reading\n";
constexpr char kLimitsHeader[] =
    "revision\tordinal\tt_s\ttrack_id\tcolumn\tside\tstencil\tfirst_cell\tlast_cell\trho_kg_m3\tp_Pa\tv_r_m_s\tv_theta_m_s"
    "\tv_phi_m_s\tB_r_T\tB_theta_T\tB_phi_T\tuncertainty\n";

void AddFields(std::string* text, std::initializer_list<std::string> fields) {
  bool first = true;
  for (const std::string& field : fields) {
    if (!first) *text += '\t';
    *text += field;
    first = false;
  }
}

// Relative difference of two fits of one side state: the largest of the
// relative differences of density and pressure and of the differences of the
// velocity and field VECTORS over the larger of the two vector magnitudes (a
// component that vanishes by symmetry has no relative difference of its
// own).  A quotient 0/0 counts as zero.
double FitVariation(const std::array<double, Analysis::kTrackComponents>& a,
                    const std::array<double, Analysis::kTrackComponents>& b) {
  using namespace Analysis;
  const auto ratio = [](double difference, double scale) { return difference == 0.0 ? 0.0 : difference / scale; };
  const auto norm3 = [](const std::array<double, kTrackComponents>& s, int first) {
    return std::sqrt(s[static_cast<std::size_t>(first)] * s[static_cast<std::size_t>(first)] +
                     s[static_cast<std::size_t>(first) + 1] * s[static_cast<std::size_t>(first) + 1] +
                     s[static_cast<std::size_t>(first) + 2] * s[static_cast<std::size_t>(first) + 2]);
  };
  const auto difference3 = [&](int first) {
    std::array<double, kTrackComponents> d{};
    for (int c = first; c < first + 3; ++c)
      d[static_cast<std::size_t>(c)] = a[static_cast<std::size_t>(c)] - b[static_cast<std::size_t>(c)];
    return norm3(d, first);
  };
  double worst = 0.0;
  for (int c : {static_cast<int>(kTrackRho), static_cast<int>(kTrackP)})
    worst = std::max(worst, ratio(std::fabs(a[static_cast<std::size_t>(c)] - b[static_cast<std::size_t>(c)]),
                                  std::max(std::fabs(a[static_cast<std::size_t>(c)]), std::fabs(b[static_cast<std::size_t>(c)]))));
  for (int first : {static_cast<int>(kTrackVr), static_cast<int>(kTrackBr)})
    worst = std::max(worst, ratio(difference3(first), std::max(norm3(a, first), norm3(b, first))));
  return worst;
}

void LimitRow(std::string* text, std::uint64_t ordinal, double time_s, int track, int column, const char* side,
              const char* stencil, int first_cell, int last_cell, const std::array<double, Analysis::kTrackComponents>& state,
              double uncertainty) {
  AddFields(text, {kLimitsRevision, std::to_string(ordinal), TableNumber(time_s), std::to_string(track), std::to_string(column),
                   side, stencil, std::to_string(first_cell), std::to_string(last_cell)});
  for (double value : state) {
    *text += '\t';
    *text += TableNumber(value);
  }
  *text += '\t';
  *text += TableNumber(uncertainty);
  *text += '\n';
}

// Both tables from the completed cuts.  The stencil cells are those of the
// tracker's rule (meridian_tracker.hpp, SIDES and MATERIAL BOUNDARY) for a
// tracker without a fault fixture, which Create requires.
void SurfaceTables(const MeridianMesh& mesh, const Analysis::TrackerOptions& options,
                   const std::vector<Analysis::TrackedCut>& cuts, std::string* surfaces, std::string* limits) {
  using namespace Analysis;
  *surfaces = kSurfacesHeader;
  *limits = kLimitsHeader;
  const std::vector<double>& r_face = mesh.r_face_m();
  const std::vector<double>& theta_face = mesh.theta_face_rad();
  for (std::size_t n = 0; n < cuts.size(); ++n) {
    const TrackedCut& cut = cuts[n];
    const std::string ordinal = std::to_string(n), time = TableNumber(cut.time_s);
    for (const ShockPoint& p : cut.front) {
      if (p.status == TrackStatus::no_candidate) continue;
      const std::size_t j = static_cast<std::size_t>(p.column);
      const bool valid = p.status == TrackStatus::resolved;
      const bool has_layer = p.i_inner >= 0 && p.i_outer >= p.i_inner && p.i_outer < mesh.nr();
      const double layer_inner = has_layer ? r_face[static_cast<std::size_t>(p.i_inner)] : kNaN;
      const double layer_outer = has_layer ? r_face[static_cast<std::size_t>(p.i_outer) + 1] : kNaN;
      const bool has_speed = p.has_centered_speed || p.has_one_sided_speed;
      const double radial_speed =
          p.has_centered_speed ? p.radial_speed_centered_m_s : (p.has_one_sided_speed ? p.radial_speed_one_sided_m_s : kNaN);
      const double variation_up = p.sides_available ? FitVariation(p.upstream, p.upstream_far) : kNaN;
      const double variation_down = p.sides_available ? FitVariation(p.downstream, p.downstream_far) : kNaN;
      AddFields(surfaces,
                {kSurfacesRevision, ordinal, time, "1", "none", "shock", p.ridge >= 0 ? std::to_string(p.ridge) : "none",
                 std::to_string(p.column), TableNumber(p.theta_rad), TableNumber(theta_face[j]), TableNumber(theta_face[j + 1]),
                 valid ? "1" : "0", TrackStatusName(p.status), TableNumber(p.radius_m), TableNumber(p.pressure_midpoint_m),
                 TableNumber(p.normal_available ? p.normal_r : kNaN), TableNumber(p.normal_available ? p.normal_theta : kNaN),
                 TableNumber(radial_speed), TableNumber(has_speed && p.normal_available ? p.normal_speed_m_s : kNaN),
                 p.has_centered_speed ? "centered" : (p.has_one_sided_speed ? "one_sided" : "none"),
                 std::to_string(p.has_centered_speed ? p.centered_cuts : (p.has_one_sided_speed ? p.one_sided_cuts : 0)),
                 p.jump_available ? ShockClassName(p.admission.shock_class) : "none",
                 TableNumber(p.jump_available ? p.compression : kNaN), TableNumber(p.jump_available ? p.obliquity_rad : kNaN),
                 TableNumber(p.jump_available ? p.mass_jump_speed_m_s : kNaN), TableNumber(layer_inner),
                 TableNumber(layer_outer), TableNumber(layer_outer - layer_inner), TableNumber(variation_up),
                 TableNumber(variation_down), TableNumber(p.jump_available ? p.residual.worst : kNaN),
                 p.jump_available ? JumpQuantityName(p.residual.worst_quantity) : "none",
                 TableNumber(p.jump_available ? p.residual.worst_either_side : kNaN),
                 TableNumber(p.jump_available ? p.frame_residual.worst : kNaN),
                 TableNumber(p.jump_available ? p.residual_far.worst : kNaN), "NaN",
                 // The second reading: a number that does not exist is NaN in the point.
                 TableNumber(p.normal2_r), TableNumber(p.normal2_theta), std::to_string(p.normal2_points),
                 TableNumber(p.normal_speed2_m_s), TableNumber(p.obliquity2_rad), TableNumber(p.compression_jump),
                 SecondReadingName(p.second)});
      *surfaces += '\n';
      if (p.sides_available && has_layer) {
        const int m = cut.margin_cells, q = options.quiet_cells, g = options.gap_cells, f = options.fit_cells;
        const int up_first = p.i_outer + m + 1, up_last = p.i_outer + m + q;
        const int down_first = p.i_inner - m - q, down_last = p.i_inner - m - 1;
        LimitRow(limits, n, cut.time_s, 1, p.column, "upstream", "quiet", up_first, up_last, p.upstream, variation_up);
        LimitRow(limits, n, cut.time_s, 1, p.column, "upstream", "far", up_last + g + 1, up_last + g + f, p.upstream_far,
                 variation_up);
        LimitRow(limits, n, cut.time_s, 1, p.column, "downstream", "quiet", down_first, down_last, p.downstream,
                 variation_down);
        LimitRow(limits, n, cut.time_s, 1, p.column, "downstream", "far", down_first - g - f, down_first - g - 1,
                 p.downstream_far, variation_down);
      }
    }
    for (const ContactPoint& p : cut.contact) {
      if (p.status == TrackStatus::no_candidate) continue;
      const std::size_t j = static_cast<std::size_t>(p.column);
      const bool valid = p.status == TrackStatus::resolved;
      const bool has_bracket = p.i_band_inner >= 0 && p.i_band_outer >= p.i_band_inner;
      const bool has_speed = p.has_centered_speed || p.has_one_sided_speed;
      const double radial_speed =
          p.has_centered_speed ? p.radial_speed_centered_m_s : (p.has_one_sided_speed ? p.radial_speed_one_sided_m_s : kNaN);
      AddFields(surfaces,
                {kSurfacesRevision, ordinal, time, "2", "none", "contact", "0", std::to_string(p.column),
                 TableNumber(p.theta_rad), TableNumber(theta_face[j]), TableNumber(theta_face[j + 1]), valid ? "1" : "0",
                 TrackStatusName(p.status), TableNumber(p.i_cross >= 0 ? p.radius_m : kNaN), "NaN",
                 TableNumber(p.normal_available ? p.normal_r : kNaN), TableNumber(p.normal_available ? p.normal_theta : kNaN),
                 TableNumber(radial_speed), TableNumber(has_speed && p.normal_available ? p.normal_speed_m_s : kNaN),
                 p.has_centered_speed ? "centered" : (p.has_one_sided_speed ? "one_sided" : "none"),
                 std::to_string(p.has_centered_speed ? p.centered_cuts : (p.has_one_sided_speed ? p.one_sided_cuts : 0)),
                 "material_boundary", "NaN", "NaN", "NaN", TableNumber(has_bracket ? p.radius_09_m : kNaN),
                 TableNumber(has_bracket ? p.radius_01_m : kNaN), TableNumber(has_bracket ? p.mixing_width_m : kNaN), "NaN",
                 "NaN", "NaN", "none", "NaN", "NaN", "NaN",
                 TableNumber(has_speed && p.normal_available ? p.material_normal_velocity_m_s : kNaN),
                 // The material boundary has no second reading.
                 "NaN", "NaN", "0", "NaN", "NaN", "NaN", "none"});
      *surfaces += '\n';
      if (p.sides_available && has_bracket) {
        const int q = options.quiet_cells;
        LimitRow(limits, n, cut.time_s, 2, p.column, "inside", "quiet", p.i_band_inner - q, p.i_band_inner - 1, p.inside, kNaN);
        LimitRow(limits, n, cut.time_s, 2, p.column, "outside", "quiet", p.i_band_outer + 1, p.i_band_outer + q, p.outside,
                 kNaN);
      }
    }
  }
}

// `symmetric` for a boundary across which the tracker may mirror a stencil.
Analysis::AngularEdge EdgeOf(MeridianBoundary boundary) {
  return boundary == MeridianBoundary::axis || boundary == MeridianBoundary::reflect ? Analysis::AngularEdge::symmetric
                                                                                     : Analysis::AngularEdge::open;
}

}  // namespace

std::string PotentialToken(const MeridianOptions& options) {
  if (options.gm_m3_s2 == 0.0) return kPotentialNone;
  char number[40];
  std::snprintf(number, sizeof number, "%.17g", options.gm_m3_s2);
  return std::string(kPotentialCellMean) + ":" + number;
}

// ---------------------------------------------------------------------------
// The recorder
// ---------------------------------------------------------------------------
struct MeridianSeriesRecorder::Impl {
  Impl(MeridianMesh m, std::shared_ptr<ProcessGroup> g) : mesh(std::move(m)), group(std::move(g)) {}
  std::optional<Archive::SeriesWriter> writer;  // on the root process
  MeridianMesh mesh;
  std::shared_ptr<ProcessGroup> group;  // the solver's; null for a solver in one process
  std::uint64_t cuts = 0;
  SeriesRunInfo info;
  int tags = 0;
  std::optional<Analysis::MeridianTracker> tracker;  // on the root process
  std::vector<Analysis::TrackedCut> tracked;
  std::array<std::uint64_t, Analysis::kRegionCodes> by_region{};
  bool have_previous = false;
  Books previous;
  std::uint64_t previous_generation = 0;
  bool failed = false, published = false;
  Error first_error;

  // Every failure after which the series cannot be continued.
  Error Spoil(Error error) {
    if (!failed) {
      failed = true;
      first_error = error;
      if (writer) writer->Abandon();
    }
    return error;
  }
  // The root's part of the three calls.
  Status Open(const std::string& target_directory, const Archive::SeriesHeader& header, const Analysis::TrackerOptions* tracking);
  Status Write(const MeridianSolver& solver, const MeridianSolution& sol, const std::vector<double>& heating_W, const MeridianPrimitives& w,
               const MeridianSolver::OperatorSample& sample, const Books& books, const FluxImbalance& imbalance);
  Status Finish(std::string* identity);
};

MeridianSeriesRecorder::MeridianSeriesRecorder(std::unique_ptr<Impl> impl) : impl_(std::move(impl)) {}
MeridianSeriesRecorder::MeridianSeriesRecorder(MeridianSeriesRecorder&&) noexcept = default;
MeridianSeriesRecorder& MeridianSeriesRecorder::operator=(MeridianSeriesRecorder&&) noexcept = default;
MeridianSeriesRecorder::~MeridianSeriesRecorder() {
  if (impl_ && !impl_->published && !impl_->failed && impl_->writer) impl_->writer->Abandon();
}

Result<MeridianSeriesRecorder> MeridianSeriesRecorder::Create(const std::string& target_directory,
                                                              const MeridianSolver& solver, const SeriesRunInfo& info) {
  const MeridianMesh& mesh = solver.mesh();
  const MeridianOptions& options = solver.options();
  if (!mesh.spherical()) return Fail(Code::unsupported, "the series archive is defined for a spherical-meridian mesh");
  if (info.tag_names.size() != static_cast<std::size_t>(options.tags))
    return Fail(Code::invalid_input, "needs one tag name per passive tag of the solver");
  if (info.track && info.tracker.fault != Analysis::TrackerFault::none)
    return Fail(Code::invalid_input, "a tracker with a fault fixture does not write an archive");

  Archive::SeriesHeader header;
  header.run_id = info.run_id;
  header.code_revision = info.code_revision;
  header.code_tree_digest = info.code_tree_digest;
  header.compiler = info.compiler;
  header.frame = info.frame;
  header.origin = info.origin;
  header.clock = info.clock;
  header.nr = static_cast<std::uint64_t>(mesh.nr());
  header.ntheta = static_cast<std::uint64_t>(mesh.ntheta());
  header.tag_names = info.tag_names;
  header.gamma = options.face.gamma;
  header.mu0_H_m = options.face.mu0;
  header.potential = PotentialToken(options);
  header.eos = info.eos;
  header.composition = info.composition;
  header.capabilities = info.capabilities;
  auto impl = std::make_unique<Impl>(mesh, solver.processes());
  impl->info = info;
  impl->tags = options.tags;
  // Gas constants and the symmetry of the angular boundaries are the solver's,
  // whatever the caller's tracker options say.
  Analysis::TrackerOptions tracker = info.tracker;
  tracker.gamma = options.face.gamma;
  tracker.mu0 = options.face.mu0;
  tracker.lower = EdgeOf(options.lower);
  tracker.upper = EdgeOf(options.upper);
  ProcessGroup* const group = impl->group.get();
  const Status opened =
      FromRoot(group, IsRoot(group) ? impl->Open(target_directory, header, info.track ? &tracker : nullptr) : Status::Ok());
  if (!opened.ok()) return opened.error();
  return MeridianSeriesRecorder(std::move(impl));
}

Status MeridianSeriesRecorder::Impl::Open(const std::string& target_directory, const Archive::SeriesHeader& header,
                                          const Analysis::TrackerOptions* tracking) {
  Result<Archive::SeriesWriter> made_writer =
      Archive::SeriesWriter::Create(target_directory, header, info.config_text, mesh.r_face_m(), mesh.theta_face_rad());
  if (!made_writer.ok()) return made_writer.error();
  writer.emplace(std::move(made_writer.value()));
  if (tracking == nullptr) return Status::Ok();
  Result<Analysis::MeridianTracker> made = Analysis::MeridianTracker::Create(mesh, *tracking);
  if (!made.ok()) {
    writer->Abandon();
    return made.error();
  }
  tracker.emplace(std::move(made.value()));
  return Status::Ok();
}

Status MeridianSeriesRecorder::Append(const MeridianSolver& solver) {
  if (!impl_) return Fail(Code::invalid_input, "the recorder was moved from");
  Impl& s = *impl_;
  if (s.failed) return s.first_error;
  if (s.published) return Fail(Code::invalid_input, "the series is already published");
  const MeridianMesh& mesh = solver.mesh();
  const MeridianOptions& options = solver.options();
  if (mesh.nr() != s.mesh.nr() || mesh.ntheta() != s.mesh.ntheta() || options.tags != s.tags)
    return Fail(Code::invalid_input, "the solver does not have the mesh and the tags of the series");
  if (solver.processes() != s.group) return Fail(Code::invalid_input, "the solver does not have the processes of the series");
  // E4: a state that no accepted step produced is not a cut.  Refused here,
  // before the archive writer sees it, so that the series stays usable.
  if (s.have_previous && !(solver.generation() > s.previous_generation))
    return Fail(Code::generation_conflict,
                "generation " + std::to_string(solver.generation()) + " does not exceed " + std::to_string(s.previous_generation) +
                    " of the last cut: the state was not produced by an accepted step");

  // Everything that every process has a part in.  The results of the first
  // three are the root's, and its outcome decides for all.
  ProcessGroup* const group = s.group.get();
  const auto outcome = [&](const auto& result) { return FromRoot(group, result.ok() ? Status::Ok() : Status(result.error())); };
  const Result<MeridianPrimitives> recovered = solver.Primitives();
  Status st = outcome(recovered);
  if (!st.ok()) return s.Spoil(st.error());
  const Result<MeridianSolver::OperatorSample> sampled = solver.SampleOperator();
  st = outcome(sampled);
  if (!st.ok()) return s.Spoil(st.error());
  const Result<const MeridianSolution*> whole = solver.WholeSolution();
  const Result<Books> books = ReadBooks(solver);  // equal on all
  if (!books.ok()) return s.Spoil(books.error());
  const FluxImbalance imbalance = solver.Imbalance();

  st = FromRoot(group, IsRoot(group) ? s.Write(solver, *whole.value(), *solver.WholeHeating_W().value(), recovered.value(), sampled.value(),
                                               books.value(), imbalance)
                                     : Status::Ok());
  if (!st.ok()) return s.Spoil(st.error());
  ++s.cuts;
  s.previous = books.value();
  s.previous_generation = solver.generation();
  s.have_previous = true;
  return Status::Ok();
}

// One cut from the accepted state `sol`, its primitives `w` and the operator
// `sample` on it, all of the whole mesh.
Status MeridianSeriesRecorder::Impl::Write(const MeridianSolver& solver, const MeridianSolution& sol, const std::vector<double>& heating_W,
                                           const MeridianPrimitives& w, const MeridianSolver::OperatorSample& sample, const Books& books,
                                           const FluxImbalance& imbalance) {
  const MeridianOptions& options = solver.options();
  const int nr = mesh.nr(), nt = mesh.ntheta();
  const std::size_t cells = mesh.cells();

  // ---- caches ---------------------------------------------------------------
  Analysis::TrackerField field;
  field.time_s = sol.time_s;
  field.rho = w.rho;
  field.p = w.p;
  field.v_r = w.v_r;
  field.v_theta = w.v_theta;
  field.B_r = w.B_r;
  field.B_theta = w.B_theta;
  field.v_phi.resize(cells);
  field.B_phi.resize(cells);
  std::vector<double> v(3 * cells), b(3 * cells), div_v(cells), div_b(cells), heat(cells, 0.0);
  double min_rho = w.rho[0], min_p = w.p[0];
  for (int i = 0; i < nr; ++i) {
    for (int j = 0; j < nt; ++j) {
      const std::size_t c = mesh.cell(i, j);
      const double lever = mesh.mean_lever_arm_m(i, j), volume = mesh.volume_m3(i, j);
      field.v_phi[c] = w.omega[c] * lever;
      field.B_phi[c] = w.beta[c] * lever;
      v[3 * c] = w.v_r[c];
      v[3 * c + 1] = w.v_theta[c];
      v[3 * c + 2] = field.v_phi[c];
      b[3 * c] = w.B_r[c];
      b[3 * c + 1] = w.B_theta[c];
      b[3 * c + 2] = field.B_phi[c];
      // Face velocities: the mean of the two neighbours, the cell's own value
      // on a boundary face (header).
      const double vr_in = i > 0 ? 0.5 * (w.v_r[mesh.cell(i - 1, j)] + w.v_r[c]) : w.v_r[c];
      const double vr_out = i < nr - 1 ? 0.5 * (w.v_r[c] + w.v_r[mesh.cell(i + 1, j)]) : w.v_r[c];
      const double vt_low = j > 0 ? 0.5 * (w.v_theta[mesh.cell(i, j - 1)] + w.v_theta[c]) : w.v_theta[c];
      const double vt_high = j < nt - 1 ? 0.5 * (w.v_theta[c] + w.v_theta[mesh.cell(i, j + 1)]) : w.v_theta[c];
      div_v[c] = (mesh.area_r_m2(i + 1, j) * vr_out - mesh.area_r_m2(i, j) * vr_in + mesh.area_theta_m2(i, j + 1) * vt_high -
                  mesh.area_theta_m2(i, j) * vt_low) /
                 volume;
      div_b[c] = CellFluxSum(mesh, sol.fluxes, i, j) / volume;
      if (!heating_W.empty()) heat[c] = heating_W[c] / volume;
      min_rho = std::min(min_rho, w.rho[c]);
      min_p = std::min(min_p, w.p[c]);
    }
  }
  if (tags > 0) field.tag = w.fraction[0];

  // ---- regions ----------------------------------------------------------------
  Analysis::TrackedCut found;
  if (tracker) {
    Result<Analysis::TrackedCut> detected = tracker->Detect(field);
    if (!detected.ok()) return detected.error();
    found = std::move(detected.value());
  } else {
    // Nothing is looked for: every column is without a candidate.
    found.time_s = sol.time_s;
    found.front.resize(static_cast<std::size_t>(nt));
    found.contact.resize(static_cast<std::size_t>(nt));
    for (int j = 0; j < nt; ++j) {
      found.front[static_cast<std::size_t>(j)].column = j;
      found.contact[static_cast<std::size_t>(j)].column = j;
    }
  }
  Result<Analysis::RegionMap> classified = Analysis::ClassifyRegions(
      mesh, found, tracker ? field.tag : std::vector<double>(), sample.radial_fallback, sample.conical_fallback, info.regions);
  if (!classified.ok()) return classified.error();
  // Flag bit 5: the faces that the shock-front switch gave the two-wave flux
  // in the evaluation of this accepted state, the same operator sample from
  // which the fallback flag is taken (DECISIONS.md item 31, reading aa).
  // Without the switch both arrays are all zero and no bit is set.
  const Status switch_marks =
      Analysis::MarkShockSwitch(mesh, sample.radial_switched, sample.conical_switched, &classified.value());
  if (!switch_marks.ok()) return switch_marks;
  const Analysis::RegionMap& map = classified.value();

  // ---- ledger -----------------------------------------------------------------
  Result<std::string> ledger = LedgerTable(have_previous ? previous : books, books, tags);
  if (!ledger.ok()) return ledger.error();

  // ---- epoch header -----------------------------------------------------------
  const MeridianCounters& counters = solver.counters();
  Archive::CutHeader header;
  header.ordinal = writer->cut_count();
  header.elapsed_s = sol.time_s;
  header.accepted_steps = counters.steps;
  header.generation = sol.generation;
  header.scope = info.scope;
  header.capability_mask = info.capability_mask;
  header.dt_s = counters.last_dt_s;
  header.cfl = counters.last_dt_s > 0.0 && sample.dt_cfl_s > 0.0 ? options.cfl * counters.last_dt_s / sample.dt_cfl_s : 0.0;
  header.min_rho_kg_m3 = min_rho;
  header.min_p_Pa = min_p;
  header.max_div_b_residual = imbalance.max_relative;
  header.fallbacks_total = counters.face_fallbacks;
  header.rejections_total = counters.halvings;

  // ---- arrays -----------------------------------------------------------------
  using Archive::ArrayRef;
  const std::uint64_t unr = static_cast<std::uint64_t>(nr), unt = static_cast<std::uint64_t>(nt);
  const std::vector<std::uint64_t> cell_shape = {unr, unt}, vector_shape = {unr, unt, 3};
  std::vector<ArrayRef> arrays;
  arrays.push_back(ArrayRef::F64("mass", cell_shape, "kg", sol.mass));
  arrays.push_back(ArrayRef::F64("pr", cell_shape, "kg.m/s", sol.pr));
  arrays.push_back(ArrayRef::F64("ptheta", cell_shape, "kg.m/s", sol.ptheta));
  arrays.push_back(ArrayRef::F64("lz", cell_shape, "kg.m2/s", sol.lz));
  arrays.push_back(ArrayRef::F64("etot", cell_shape, "J", sol.etot));
  arrays.push_back(ArrayRef::F64("flux_r", {unr + 1, unt}, "Wb", sol.fluxes.flux_r));
  arrays.push_back(ArrayRef::F64("flux_theta", {unr, unt + 1}, "Wb", sol.fluxes.flux_theta));
  arrays.push_back(ArrayRef::F64("flux_phi", cell_shape, "Wb", sol.fluxes.flux_phi));
  for (int q = 0; q < tags; ++q)
    arrays.push_back(ArrayRef::F64("tag_mass_" + std::to_string(q), cell_shape, "kg", sol.tag_mass[static_cast<std::size_t>(q)]));
  arrays.push_back(ArrayRef::F64("rho", cell_shape, "kg/m3", w.rho));
  arrays.push_back(ArrayRef::F64("p", cell_shape, "Pa", w.p));
  arrays.push_back(ArrayRef::F64("v", vector_shape, "m/s", v));
  arrays.push_back(ArrayRef::F64("B", vector_shape, "T", b));
  arrays.push_back(ArrayRef::F64("div_v", cell_shape, "1/s", div_v));
  arrays.push_back(ArrayRef::F64("heat", cell_shape, "W/m3", heat));
  arrays.push_back(ArrayRef::F64("div_B", cell_shape, "T/m", div_b));
  arrays.push_back(ArrayRef::U8("region", cell_shape, "1", map.region));
  arrays.push_back(ArrayRef::U8("valid", cell_shape, "1", map.valid));
  arrays.push_back(ArrayRef::U32("flags", cell_shape, "1", map.flags));
  const Status appended = writer->AppendCut(header, arrays, ledger.value());
  if (!appended.ok()) return appended;

  for (int code = 0; code < Analysis::kRegionCodes; ++code)
    by_region[static_cast<std::size_t>(code)] += map.cells_by_region[static_cast<std::size_t>(code)];
  if (tracker) tracked.push_back(std::move(found));
  return Status::Ok();
}

Result<std::string> MeridianSeriesRecorder::Publish() {
  if (!impl_) return Fail(Code::invalid_input, "the recorder was moved from");
  Impl& s = *impl_;
  if (s.failed) return s.first_error;
  if (s.published) return Fail(Code::invalid_input, "the series is already published");
  if (!s.have_previous) return s.Spoil(Fail(Code::invalid_input, "a series needs at least one cut"));
  std::string identity;
  ProcessGroup* const group = s.group.get();
  const Status st = FromRoot(group, IsRoot(group) ? s.Finish(&identity) : Status::Ok());
  if (!st.ok()) return s.Spoil(st.error());
  BroadcastText(group, 0, &identity);
  s.published = true;
  return identity;
}

Status MeridianSeriesRecorder::Impl::Finish(std::string* identity) {
  std::string surfaces = kSurfacesHeader, limits = kLimitsHeader;
  if (tracker) {
    const Status completed = tracker->Complete(&tracked);
    if (!completed.ok()) return completed;
    SurfaceTables(mesh, tracker->options(), tracked, &surfaces, &limits);
  }
  Status added = writer->AddTrackTable("surfaces", surfaces);
  if (added.ok()) added = writer->AddTrackTable("limits", limits);
  if (!added.ok()) return added;
  const Result<std::string> sealed = writer->Publish();
  if (!sealed.ok()) return sealed.error();
  *identity = sealed.value();
  return Status::Ok();
}

void MeridianSeriesRecorder::Abandon() {
  if (!impl_ || impl_->published || impl_->failed) return;
  impl_->Spoil(Fail(Code::invalid_input, "the series was abandoned"));
}

std::uint64_t MeridianSeriesRecorder::cuts() const { return impl_ ? impl_->cuts : 0; }
bool MeridianSeriesRecorder::published() const { return impl_ && impl_->published; }
const std::vector<Analysis::TrackedCut>& MeridianSeriesRecorder::tracked() const { return impl_->tracked; }
const std::array<std::uint64_t, Analysis::kRegionCodes>& MeridianSeriesRecorder::cells_by_region() const {
  return impl_->by_region;
}

}  // namespace AMPS::MHD
