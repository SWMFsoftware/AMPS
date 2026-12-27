// analysis/meridian_tracker.cpp -- see amps_mhd/analysis/meridian_tracker.hpp.
#include "amps_mhd/analysis/meridian_tracker.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>

namespace AMPS::MHD::Analysis {
namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr char kOp[] = "Analysis::MeridianTracker";

Error Invalid(const std::string& detail) { return MakeError(Code::invalid_input, kOp, detail); }

using SideState = std::array<double, kTrackComponents>;
SideState NaNState() {
  SideState s;
  s.fill(kNaN);
  return s;
}

// A closed range of radial cell indices; empty when last < first.
struct CellRange {
  int first = 0, last = -1;
  bool Inside(int lo, int hi) const { return first >= lo && last <= hi; }
  bool Touches(int lo, int hi) const { return first <= hi && last >= lo; }
};

// Value at x0 of the least-squares straight line through (x, y); at least two
// points with distinct x.
double LineAt(const std::vector<double>& x, const std::vector<double>& y, double x0) {
  const std::size_t n = x.size();
  double xm = 0.0, ym = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    xm += x[k];
    ym += y[k];
  }
  xm /= static_cast<double>(n);
  ym /= static_cast<double>(n);
  double sxx = 0.0, sxy = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    sxx += (x[k] - xm) * (x[k] - xm);
    sxy += (x[k] - xm) * (y[k] - ym);
  }
  return ym + sxy / sxx * (x0 - xm);
}

// Total pressure p + |B|^2/(2 mu0) of a side state [Pa].
double TotalPressure(const SideState& s, double mu0) {
  return s[kTrackP] + 0.5 * (s[kTrackBr] * s[kTrackBr] + s[kTrackBtheta] * s[kTrackBtheta] + s[kTrackBphi] * s[kTrackBphi]) / mu0;
}

// Union-find over candidate numbers.
struct Sets {
  std::vector<int> parent;
  explicit Sets(std::size_t n) : parent(n) {
    for (std::size_t k = 0; k < n; ++k) parent[k] = static_cast<int>(k);
  }
  int Find(int a) {
    while (parent[a] != a) {
      parent[a] = parent[parent[a]];
      a = parent[a];
    }
    return a;
  }
  void Join(int a, int b) { parent[Find(a)] = Find(b); }
};

// An angular sample that may lie beyond a symmetric boundary: the column the
// data come from, the angle of the sample and the sign of a theta component
// there (-1 for a mirrored sample).
struct AngularSample {
  int column = 0;
  double theta = 0.0, theta_sign = 1.0;
};
// False when no data exist at angular index j (beyond an open boundary, or
// further beyond a symmetric one than the mesh is wide).
bool SampleAt(const MeridianMesh& mesh, const TrackerOptions& o, int j, AngularSample* s) {
  const int nt = mesh.ntheta();
  if (j >= 0 && j < nt) {
    *s = {j, mesh.centroid_theta_rad(j), 1.0};
    return true;
  }
  if (j < 0) {
    const int jj = -1 - j;
    if (o.lower != AngularEdge::symmetric || jj >= nt) return false;
    *s = {jj, 2.0 * mesh.theta_face_rad().front() - mesh.centroid_theta_rad(jj), -1.0};
    return true;
  }
  const int jj = 2 * nt - 1 - j;
  if (o.upper != AngularEdge::symmetric || jj < 0) return false;
  *s = {jj, 2.0 * mesh.theta_face_rad().back() - mesh.centroid_theta_rad(jj), -1.0};
  return true;
}

// The component arrays of a field in the order of TrackComponent.
std::array<const std::vector<double>*, kTrackComponents> Arrays(const TrackerField& f) {
  return {&f.rho, &f.p, &f.v_r, &f.v_theta, &f.v_phi, &f.B_r, &f.B_theta, &f.B_phi};
}

// The state of the cells `set` of column j, fitted by a straight line in ln r
// and evaluated at r_eval (header, SIDES).
SideState FitSet(const MeridianMesh& mesh, const TrackerField& f, int j, const CellRange& set, double r_eval) {
  const auto arrays = Arrays(f);
  std::vector<double> x, y;
  for (int i = set.first; i <= set.last; ++i) x.push_back(std::log(mesh.centroid_r_m(i)));
  y.resize(x.size());
  const double x0 = std::log(r_eval);
  SideState s;
  for (int k = 0; k < kTrackComponents; ++k) {
    const bool logarithm = k == kTrackRho || k == kTrackP;  // positive quantities
    const bool flux = k == kTrackBr;                        // r^2 B_r
    for (int i = set.first; i <= set.last; ++i) {
      const double value = (*arrays[k])[mesh.cell(i, j)];
      const double r = mesh.centroid_r_m(i);
      y[i - set.first] = logarithm ? std::log(value) : flux ? r * r * value : value;
    }
    const double fitted = LineAt(x, y, x0);
    s[k] = logarithm ? std::exp(fitted) : flux ? fitted / (r_eval * r_eval) : fitted;
  }
  return s;
}

// Slope b of the least-squares parabola y = a + b u + c u^2 through the
// points (u, y); false with fewer than three points.  u is scaled by its
// largest magnitude for the solve.
bool ParabolaSlope(const std::vector<double>& u, const std::vector<double>& y, double* slope) {
  const std::size_t n = u.size();
  if (n < 3) return false;
  double scale = 0.0;
  for (double v : u) scale = std::fmax(scale, std::fabs(v));
  if (!(scale > 0.0)) return false;
  double s[5] = {0.0, 0.0, 0.0, 0.0, 0.0}, t[3] = {0.0, 0.0, 0.0};
  for (std::size_t k = 0; k < n; ++k) {
    const double w = u[k] / scale;
    double power = 1.0;
    for (int e = 0; e < 5; ++e) {
      s[e] += power;
      if (e < 3) t[e] += power * y[k];
      power *= w;
    }
  }
  // Normal equations [s0 s1 s2; s1 s2 s3; s2 s3 s4] (a, b, c) = (t0, t1, t2),
  // solved for b by Cramer's rule.
  const double det = s[0] * (s[2] * s[4] - s[3] * s[3]) - s[1] * (s[1] * s[4] - s[3] * s[2]) + s[2] * (s[1] * s[3] - s[2] * s[2]);
  if (!(std::fabs(det) > 0.0)) return false;
  const double det_b = s[0] * (t[1] * s[4] - s[3] * t[2]) - t[0] * (s[1] * s[4] - s[3] * s[2]) + s[2] * (s[1] * t[2] - t[1] * s[2]);
  *slope = det_b / det / scale;
  return std::isfinite(*slope);
}

// The slope d ln r / d theta of a surface at column j from the columns within
// `half_width` that have a radius (`has[k]`), mirrored across a symmetric
// boundary.  False with fewer than three points.
bool SurfaceSlope(const MeridianMesh& mesh, const TrackerOptions& o, const std::vector<double>& radius, const std::vector<bool>& has,
                  int j, double* slope) {
  std::vector<double> u, y;
  const double theta_j = mesh.centroid_theta_rad(j);
  for (int k = j - o.surface_fit_half_width; k <= j + o.surface_fit_half_width; ++k) {
    AngularSample s;
    if (!SampleAt(mesh, o, k, &s) || !has[s.column]) continue;
    u.push_back(s.theta - theta_j);
    y.push_back(std::log(radius[s.column]));
  }
  return ParabolaSlope(u, y, slope);
}

// The second fit of the slope (header, SECOND READING): as SurfaceSlope, over
// the columns whose centroid angle lies within `half_angle` (times 1 + 1e-9)
// of that of column j.  Each side is walked outward from the column until a
// sample lies beyond the half-angle or no data exist (an open boundary, or
// the far end of a mirrored mesh); a column without a radius is passed over.
// `points` receives the number of samples that entered, also when they are
// fewer than three and the function returns false.
bool SurfaceSlopeWithinAngle(const MeridianMesh& mesh, const TrackerOptions& o, const std::vector<double>& radius,
                             const std::vector<bool>& has, int j, double half_angle, double* slope, int* points) {
  std::vector<double> u, y;
  const double theta_j = mesh.centroid_theta_rad(j);
  const double reach = half_angle * (1.0 + 1e-9);
  const auto take = [&](const AngularSample& s) {
    if (!has[s.column]) return;
    u.push_back(s.theta - theta_j);
    y.push_back(std::log(radius[s.column]));
  };
  AngularSample own;
  if (SampleAt(mesh, o, j, &own)) take(own);
  for (int direction : {-1, 1}) {
    for (int k = j + direction;; k += direction) {
      AngularSample s;
      if (!SampleAt(mesh, o, k, &s) || std::fabs(s.theta - theta_j) > reach) break;
      take(s);
    }
  }
  *points = static_cast<int>(u.size());
  return ParabolaSlope(u, y, slope);
}

// The state of a side in the frame of the normal (n_r, n_theta): n, the
// in-plane tangent t = (-n_theta, n_r), and e_phi.
JumpState Rotate(const SideState& s, double n_r, double n_theta) {
  JumpState q;
  q.rho = s[kTrackRho];
  q.p = s[kTrackP];
  q.vn = s[kTrackVr] * n_r + s[kTrackVtheta] * n_theta;
  q.vt = -s[kTrackVr] * n_theta + s[kTrackVtheta] * n_r;
  q.vz = s[kTrackVphi];
  q.Bn = s[kTrackBr] * n_r + s[kTrackBtheta] * n_theta;
  q.Bt = -s[kTrackBr] * n_theta + s[kTrackBtheta] * n_r;
  q.Bz = s[kTrackBphi];
  return q;
}

}  // namespace

const char* TrackStatusName(TrackStatus s) {
  switch (s) {
    case TrackStatus::resolved: return "resolved";
    case TrackStatus::no_candidate: return "no_candidate";
    case TrackStatus::folded: return "folded";
    case TrackStatus::side_missing: return "side_missing";
    case TrackStatus::crosses_layer: return "crosses_layer";
    case TrackStatus::sides_not_distinct: return "sides_not_distinct";
    case TrackStatus::normal_unresolved: return "normal_unresolved";
    case TrackStatus::speed_unresolved: return "speed_unresolved";
    case TrackStatus::bracket_missing: return "bracket_missing";
  }
  return "unknown";
}

const char* SecondReadingName(SecondReading s) {
  switch (s) {
    case SecondReading::off: return "off";
    case SecondReading::no_normal: return "no_normal";
    case SecondReading::no_speed: return "no_speed";
    case SecondReading::no_sides: return "no_sides";
    case SecondReading::no_root: return "no_root";
    case SecondReading::ok: return "ok";
  }
  return "unknown";
}

Result<MeridianTracker> MeridianTracker::Create(MeridianMesh mesh, TrackerOptions o) {
  if (!mesh.spherical()) return Invalid("the tracker needs a spherical-meridian mesh");
  if (!(o.gamma > 1.0) || !(o.mu0 > 0.0)) return Invalid("needs gamma > 1 and mu0 > 0");
  if (o.detection_width < 2 || o.detection_width % 2 != 0) return Invalid("the detection width must be even and at least 2");
  if (o.quiet_cells < 2 || o.fit_cells < 2 || o.gap_cells < 0) return Invalid("needs quiet_cells >= 2, fit_cells >= 2, gap_cells >= 0");
  if (!(o.layer_edge_fraction > 0.0 && o.layer_edge_fraction < 1.0)) return Invalid("layer_edge_fraction must lie in (0, 1)");
  if (!(o.seed_speed_fraction > 0.0) || !(o.equality_tolerance >= 0.0)) return Invalid("seed_speed_fraction > 0 and equality_tolerance >= 0");
  if (o.surface_fit_half_width < 1) return Invalid("surface_fit_half_width must be at least 1");
  if (o.speed_fit_half_width < 1) return Invalid("speed_fit_half_width must be at least 1");
  if (!std::isfinite(o.surface_fit_half_angle_rad) || o.surface_fit_half_angle_rad < 0.0)
    return Invalid("surface_fit_half_angle_rad must be finite and not negative");
  return MeridianTracker(std::move(mesh), o);
}

Result<TrackedCut> MeridianTracker::Detect(const TrackerField& field) const { return Detect(field, options_.detection_width); }

Result<TrackedCut> MeridianTracker::Detect(const TrackerField& f, int width) const {
  const MeridianMesh& mesh = mesh_;
  const TrackerOptions& o = options_;
  const int nr = mesh.nr(), nt = mesh.ntheta();
  const std::size_t cells = mesh.cells();
  if (width < 2 || width % 2 != 0) return Invalid("the detection width must be even and at least 2");
  const auto arrays = Arrays(f);
  for (const std::vector<double>* a : arrays)
    if (a->size() != cells) return Invalid("a field array does not have one value per cell");
  if (!f.tag.empty() && f.tag.size() != cells) return Invalid("the tag array does not have one value per cell");
  if (!std::isfinite(f.time_s)) return Invalid("the time of the cut is not finite");
  for (std::size_t c = 0; c < cells; ++c) {
    for (const std::vector<double>* a : arrays)
      if (!std::isfinite((*a)[c])) return MakeError(Code::nonphysical, kOp, "a field value is not finite");
    if (!(f.rho[c] > 0.0) || !(f.p[c] > 0.0)) return MakeError(Code::nonphysical, kOp, "density and pressure must be positive");
    if (!f.tag.empty() && !std::isfinite(f.tag[c])) return MakeError(Code::nonphysical, kOp, "a tag value is not finite");
  }
  const int half = width / 2;
  TrackedCut cut;
  cut.time_s = f.time_s;
  cut.detection_width = width;
  cut.margin_cells = half;
  cut.front.resize(nt);
  cut.contact.resize(nt);
  for (int j = 0; j < nt; ++j) {
    cut.front[j].column = cut.contact[j].column = j;
    cut.front[j].theta_rad = cut.contact[j].theta_rad = mesh.centroid_theta_rad(j);
    cut.front[j].radius_m = cut.front[j].pressure_midpoint_m = kNaN;
    cut.front[j].upstream = cut.front[j].downstream = cut.front[j].upstream_far = cut.front[j].downstream_far = NaNState();
    cut.contact[j].radius_m = cut.contact[j].radius_09_m = cut.contact[j].radius_01_m = cut.contact[j].mixing_width_m = kNaN;
    cut.contact[j].v_r_m_s = cut.contact[j].v_theta_m_s = kNaN;
    cut.contact[j].inside = cut.contact[j].outside = NaNState();
  }

  // ---- total pressure and the compression indicator ---------------------------------
  // The indicator exists for half <= i <= nr - 1 - half.
  const int lo = half, hi = nr - 1 - half;
  std::vector<double> total_pressure(cells), indicator(cells, kNaN);
  for (std::size_t c = 0; c < cells; ++c)
    total_pressure[c] = f.p[c] + 0.5 * (f.B_r[c] * f.B_r[c] + f.B_theta[c] * f.B_theta[c] + f.B_phi[c] * f.B_phi[c]) / o.mu0;
  for (int j = 0; j < nt; ++j) {
    // The angular ends of the stencil; at an open boundary it is shortened.
    AngularSample below, above;
    int c = j - half, d = j + half;
    while (!SampleAt(mesh, o, c, &below)) ++c;
    while (!SampleAt(mesh, o, d, &above)) --d;
    const double sin_j = std::sin(mesh.centroid_theta_rad(j));
    for (int i = lo; i <= hi; ++i) {
      const double r = mesh.centroid_r_m(i), ra = mesh.centroid_r_m(i - half), rb = mesh.centroid_r_m(i + half);
      const double radial = (rb * rb * f.v_r[mesh.cell(i + half, j)] - ra * ra * f.v_r[mesh.cell(i - half, j)]) / (r * r * (rb - ra));
      double angular = 0.0;
      if (above.theta > below.theta)
        angular = (std::sin(above.theta) * above.theta_sign * f.v_theta[mesh.cell(i, above.column)] -
                   std::sin(below.theta) * below.theta_sign * f.v_theta[mesh.cell(i, below.column)]) /
                  (r * sin_j * (above.theta - below.theta));
      indicator[mesh.cell(i, j)] = -(radial + angular);
    }
  }

  // ---- the material boundary of every column -------------------------------------------
  if (!f.tag.empty()) {
    for (int j = 0; j < nt; ++j) {
      ContactPoint& p = cut.contact[j];
      const auto tag = [&](int i) { return f.tag[mesh.cell(i, j)]; };
      // Radius between the centroids of i and i + 1 where the tag takes `level`.
      const auto crossing = [&](int i, double level) {
        const double r0 = mesh.centroid_r_m(i), r1 = mesh.centroid_r_m(i + 1);
        return r0 + (level - tag(i)) / (tag(i + 1) - tag(i)) * (r1 - r0);
      };
      // The outermost crossing of 1/2 from inside to outside.
      int at = -1;
      for (int i = nr - 2; i >= 0; --i)
        if (tag(i) >= 0.5 && tag(i + 1) < 0.5) {
          at = i;
          break;
        }
      if (at < 0) continue;  // no_candidate
      p.i_cross = at;
      p.radius_m = crossing(at, 0.5);
      // The bracket: 0.9 inside the crossing, 0.1 outside it.
      int in = -1, out = -1;
      for (int i = at; i >= 0; --i)
        if (tag(i) >= 0.9 && tag(i + 1) < 0.9) {
          in = i;
          break;
        }
      for (int i = at; i <= nr - 2; ++i)
        if (tag(i) >= 0.1 && tag(i + 1) < 0.1) {
          out = i;
          break;
        }
      if (in < 0 || out < 0) {
        p.status = TrackStatus::bracket_missing;
        continue;
      }
      p.radius_09_m = crossing(in, 0.9);
      p.radius_01_m = crossing(out, 0.1);
      p.mixing_width_m = p.radius_01_m - p.radius_09_m;
      p.i_band_inner = in;        // the last cell with tag >= 0.9
      p.i_band_outer = out + 1;   // the first cell with tag < 0.1
      // Material velocity at the crossing.
      const double w = (p.radius_m - mesh.centroid_r_m(at)) / (mesh.centroid_r_m(at + 1) - mesh.centroid_r_m(at));
      p.v_r_m_s = (1.0 - w) * f.v_r[mesh.cell(at, j)] + w * f.v_r[mesh.cell(at + 1, j)];
      p.v_theta_m_s = (1.0 - w) * f.v_theta[mesh.cell(at, j)] + w * f.v_theta[mesh.cell(at + 1, j)];
      // Quiet-cell fits on the two sides of the band (recorded, not judged).
      const CellRange inside{p.i_band_inner - o.quiet_cells, p.i_band_inner - 1};
      const CellRange outside{p.i_band_outer + 1, p.i_band_outer + o.quiet_cells};
      if (inside.Inside(0, nr - 1) && outside.Inside(0, nr - 1)) {
        p.inside = FitSet(mesh, f, j, inside, p.radius_m);
        p.outside = FitSet(mesh, f, j, outside, p.radius_m);
        p.sides_available = true;
      }
      p.status = TrackStatus::resolved;  // the normal is still to be established
    }
  }

  // ---- candidates of every column ----------------------------------------------------------
  // first_of[j] .. first_of[j + 1] - 1 are the candidates of column j, by radius.
  std::vector<int> first_of(nt + 1, 0);
  // `owner[k]`: the candidate whose layer holds the maximum of candidate k
  // (itself when it has a layer of its own).
  std::vector<int> owner;
  for (int j = 0; j < nt; ++j) {
    first_of[j] = static_cast<int>(cut.candidates.size());
    const auto D = [&](int i) { return indicator[mesh.cell(i, j)]; };
    // Interior maxima of the range where the indicator exists.
    for (int i = lo + 1; i <= hi - 1; ++i) {
      if (!(D(i) > 0.0 && D(i) > D(i - 1) && D(i) >= D(i + 1))) continue;
      const std::size_t c = mesh.cell(i, j);
      const double stencil = mesh.centroid_r_m(i + half) - mesh.centroid_r_m(i - half);
      const double b2 = f.B_r[c] * f.B_r[c] + f.B_theta[c] * f.B_theta[c] + f.B_phi[c] * f.B_phi[c];
      const double fast = std::sqrt((o.gamma * f.p[c] + b2 / o.mu0) / f.rho[c]);  // perpendicular fast speed, the largest
      const double drop = D(i) * stencil;
      const double p_in = total_pressure[mesh.cell(i - half, j)], p_out = total_pressure[mesh.cell(i + half, j)];
      if (!(drop >= o.seed_speed_fraction * fast) || p_in == p_out) continue;
      CompressionCandidate k;
      k.column = j;
      k.i_peak = i;
      k.upstream_outward = p_in > p_out;
      k.peak_indicator_s = D(i);
      k.velocity_drop_m_s = drop;
      // The layer: the run around the maximum above the edge fraction.
      const double edge = o.layer_edge_fraction * D(i);
      k.i_inner = k.i_outer = i;
      while (k.i_inner > lo && D(k.i_inner - 1) >= edge) --k.i_inner;
      while (k.i_outer < hi && D(k.i_outer + 1) >= edge) ++k.i_outer;
      k.layer_clipped = k.i_inner == lo || k.i_outer == hi;
      // The centre: weights are the excess over the edge value, so a cell
      // enters the layer with zero weight.  The maximum itself has a positive
      // weight, so the sum cannot vanish.
      double weight = 0.0, moment = 0.0;
      for (int m = k.i_inner; m <= k.i_outer; ++m) {
        const double w = (D(m) - edge) * mesh.dr_m(m);
        weight += w;
        moment += w * mesh.centroid_r_m(m);
      }
      k.centre_m = moment / weight;
      cut.candidates.push_back(k);
    }
  }
  first_of[nt] = static_cast<int>(cut.candidates.size());
  const int n_candidates = static_cast<int>(cut.candidates.size());
  // A candidate whose maximum lies inside the layer of a stronger candidate
  // of the same column is part of that layer: it is retained and has no layer
  // of its own (section 13: "connected ... layers"; "including weak and
  // merging ones").
  owner.resize(n_candidates);
  for (int j = 0; j < nt; ++j)
    for (int a = first_of[j]; a < first_of[j + 1]; ++a) {
      owner[a] = a;
      double strongest = cut.candidates[a].peak_indicator_s;
      for (int b = first_of[j]; b < first_of[j + 1]; ++b) {
        const CompressionCandidate& other = cut.candidates[b];
        if (b != a && other.peak_indicator_s > strongest && cut.candidates[a].i_peak >= other.i_inner &&
            cut.candidates[a].i_peak <= other.i_outer) {
          owner[a] = b;
          strongest = other.peak_indicator_s;
        }
      }
    }
  const auto own_layer = [&](int k) { return owner[k] == k; };

  // ---- ridges: layers of neighbouring columns that overlap or touch ---------------------------
  Sets sets(static_cast<std::size_t>(n_candidates));
  for (int j = 0; j + 1 < nt; ++j)
    for (int a = first_of[j]; a < first_of[j + 1]; ++a) {
      if (!own_layer(a)) continue;
      for (int b = first_of[j + 1]; b < first_of[j + 2]; ++b) {
        if (!own_layer(b)) continue;
        const CompressionCandidate& p = cut.candidates[a];
        const CompressionCandidate& q = cut.candidates[b];
        if (p.i_inner - 1 <= q.i_outer && q.i_inner - 1 <= p.i_outer) sets.Join(a, b);
      }
    }
  {
    std::vector<int> number(n_candidates, -1);
    for (int k = 0; k < n_candidates; ++k) {
      const int root = sets.Find(own_layer(k) ? k : owner[k]);
      if (number[root] < 0) number[root] = cut.ridges++;
      cut.candidates[k].ridge = number[root];
    }
    cut.ridge_folded.assign(cut.ridges, false);
    // Folded: two layers of one ridge in one column.
    for (int j = 0; j < nt; ++j)
      for (int a = first_of[j]; a < first_of[j + 1]; ++a)
        for (int b = a + 1; b < first_of[j + 1]; ++b)
          if (own_layer(a) && own_layer(b) && cut.candidates[a].ridge == cut.candidates[b].ridge)
            cut.ridge_folded[cut.candidates[a].ridge] = true;
  }

  // ---- the front of every column -------------------------------------------------------------
  std::vector<double> radius(nt, kNaN);
  std::vector<bool> has_radius(nt, false);
  for (int j = 0; j < nt; ++j) {
    ShockPoint& p = cut.front[j];
    // The outermost layer whose upstream side lies outward.
    int k = -1;
    for (int a = first_of[j + 1] - 1; a >= first_of[j]; --a)
      if (own_layer(a) && cut.candidates[a].upstream_outward) {
        k = a;
        break;
      }
    if (k < 0) continue;  // no_candidate
    const CompressionCandidate& c = cut.candidates[k];
    p.ridge = c.ridge;
    p.i_peak = c.i_peak;
    p.i_inner = c.i_inner;
    p.i_outer = c.i_outer;
    if (cut.ridge_folded[c.ridge]) {
      p.status = TrackStatus::folded;  // no single-valued radius, no state
      continue;
    }
    p.radius_m = c.centre_m;
    radius[j] = c.centre_m;
    has_radius[j] = true;

    // ---- the side sets (header, SIDES) ----------------------------------------------
    // `half` cells next to the layer are the margin: they belong to the
    // differences of the layer's edge cells.
    CellRange up_near{c.i_outer + half + 1, c.i_outer + half + o.quiet_cells};
    CellRange up_far{up_near.last + o.gap_cells + 1, up_near.last + o.gap_cells + o.fit_cells};
    CellRange down_near{c.i_inner - half - o.quiet_cells, c.i_inner - half - 1};
    CellRange down_far{down_near.first - o.gap_cells - o.fit_cells, down_near.first - o.gap_cells - 1};
    if (o.fault == TrackerFault::fit_through_jump) {
      // Defect: the sets start at the maximum of the layer.
      up_near = {c.i_peak, c.i_peak + o.quiet_cells - 1};
      up_far = {up_near.last + o.gap_cells + 1, up_near.last + o.gap_cells + o.fit_cells};
      down_near = {c.i_peak - o.quiet_cells, c.i_peak - 1};
      down_far = {down_near.first - o.gap_cells - o.fit_cells, down_near.first - o.gap_cells - 1};
    } else if (o.fault == TrackerFault::same_plateau) {
      // Defect: the downstream sets are taken on the upstream side.
      down_near = {up_far.last + 1, up_far.last + o.quiet_cells};
      down_far = {down_near.last + o.gap_cells + 1, down_near.last + o.gap_cells + o.fit_cells};
    }
    const CellRange* all[4] = {&up_near, &up_far, &down_near, &down_far};
    bool inside_mesh = !c.layer_clipped;
    for (const CellRange* s : all)
      if (!s->Inside(0, nr - 1)) inside_mesh = false;
    if (!inside_mesh) {
      p.status = TrackStatus::side_missing;
      continue;
    }
    // Another layer or the band of the material boundary anywhere between
    // the far ends of the two sides: a fit crosses it.
    CellRange span{c.i_inner, c.i_outer};
    for (const CellRange* s : all) {
      span.first = std::min(span.first, s->first);
      span.last = std::max(span.last, s->last);
    }
    bool crosses = false;
    for (int b = first_of[j]; b < first_of[j + 1]; ++b)
      if (b != k && own_layer(b) && span.Touches(cut.candidates[b].i_inner, cut.candidates[b].i_outer)) crosses = true;
    {
      const ContactPoint& contact = cut.contact[j];
      if (contact.i_band_inner >= 0 && span.Touches(contact.i_band_inner, contact.i_band_outer)) crosses = true;
    }
    if (crosses) {
      p.status = TrackStatus::crosses_layer;
      continue;
    }
    p.upstream = FitSet(mesh, f, j, up_near, p.radius_m);
    p.upstream_far = FitSet(mesh, f, j, up_far, p.radius_m);
    p.downstream = FitSet(mesh, f, j, down_near, p.radius_m);
    p.downstream_far = FitSet(mesh, f, j, down_far, p.radius_m);
    p.sides_available = true;
    // Side identity: each side's sets lie outside the layer on that side, and
    // the downstream total pressure exceeds the upstream one.
    const bool placed = up_near.first > c.i_outer + half && up_far.first > c.i_outer + half && down_near.last < c.i_inner - half &&
                        down_far.last < c.i_inner - half;
    const double p_up = TotalPressure(p.upstream, o.mu0), p_down = TotalPressure(p.downstream, o.mu0);
    p.side_identity = placed && p_down > p_up;
    // The pressure midpoint: where the total pressure of the column crosses
    // the mean of the two plateau values, searched inward from one cell
    // beyond the layer and its margin on the upstream side.
    {
      const double mid = 0.5 * (p_up + p_down);
      const int from = std::max(c.i_inner - half - 1, 0), to = std::min(c.i_outer + half + 1, nr - 1);
      for (int i = to - 1; i >= from; --i) {
        const double a = total_pressure[mesh.cell(i, j)] - mid, b = total_pressure[mesh.cell(i + 1, j)] - mid;
        if ((a >= 0.0) != (b >= 0.0)) {
          const double r0 = mesh.centroid_r_m(i), r1 = mesh.centroid_r_m(i + 1);
          p.pressure_midpoint_m = r0 + a / (a - b) * (r1 - r0);
          break;
        }
      }
    }
    p.status = p.side_identity ? TrackStatus::resolved : TrackStatus::sides_not_distinct;
  }

  // ---- normals ------------------------------------------------------------------------------
  // The front: only columns of the same ridge enter the fit of a column.
  for (int j = 0; j < nt; ++j) {
    ShockPoint& p = cut.front[j];
    // With the second reading asked for, a point without a second normal
    // says so, whatever the reason (also a point without a radius).
    if (o.surface_fit_half_angle_rad > 0.0) p.second = SecondReading::no_normal;
    if (!has_radius[j]) continue;
    std::vector<bool> same(nt, false);
    for (int k = 0; k < nt; ++k) same[k] = has_radius[k] && cut.front[k].ridge == p.ridge;
    if (SurfaceSlope(mesh, o, radius, same, j, &p.slope)) {
      const double norm = std::sqrt(1.0 + p.slope * p.slope);
      p.normal_r = 1.0 / norm;
      p.normal_theta = -p.slope / norm;
      p.normal_available = true;
    } else if (p.status == TrackStatus::resolved) {
      p.status = TrackStatus::normal_unresolved;
    }
    // The second normal (header, SECOND READING), beside the first: it
    // changes neither the status nor any number set above.
    if (o.surface_fit_half_angle_rad > 0.0) {
      double slope2 = 0.0;
      if (SurfaceSlopeWithinAngle(mesh, o, radius, same, j, o.surface_fit_half_angle_rad, &slope2, &p.normal2_points)) {
        const double norm = std::sqrt(1.0 + slope2 * slope2);
        p.slope2 = slope2;
        p.normal2_r = 1.0 / norm;
        p.normal2_theta = -slope2 / norm;
        p.normal2_available = true;
        p.second = SecondReading::no_speed;  // until Complete has a rate
      } else {
        p.second = SecondReading::no_normal;
      }
    }
  }
  // The material boundary.
  {
    std::vector<double> rc(nt, kNaN);
    std::vector<bool> has(nt, false);
    for (int j = 0; j < nt; ++j)
      if (cut.contact[j].status == TrackStatus::resolved) {
        rc[j] = cut.contact[j].radius_m;
        has[j] = true;
      }
    for (int j = 0; j < nt; ++j) {
      ContactPoint& p = cut.contact[j];
      if (!has[j]) continue;
      if (SurfaceSlope(mesh, o, rc, has, j, &p.slope)) {
        const double norm = std::sqrt(1.0 + p.slope * p.slope);
        p.normal_r = 1.0 / norm;
        p.normal_theta = -p.slope / norm;
        p.normal_available = true;
      } else {
        p.status = TrackStatus::normal_unresolved;
      }
    }
  }
  return cut;
}

namespace {

// Rate of change of a tracked radius at cut n from time fits (header, SHOCK
// FRONT).  `radius[k]` is the radius at cut k, NaN where the surface has none;
// `time[k]` the time of cut k, strictly ascending.
struct TimeFits {
  bool has_centered = false, has_one_sided = false;
  int centered_cuts = 0, one_sided_cuts = 0;
  double centered = 0.0, one_sided = 0.0;  // [m s^-1]
};

// d(radius)/dt at cut n from the cuts first..last (an unbroken run that holds
// n): the two-point difference for two cuts, else the least-squares parabola
// in time, differentiated at the cut.  False when the fit is singular.
bool FitRate(const std::vector<double>& time, const std::vector<double>& radius, int first, int last, int n, double* rate) {
  if (last - first == 1) {
    *rate = (radius[last] - radius[first]) / (time[last] - time[first]);
    return std::isfinite(*rate);
  }
  std::vector<double> u, y;
  for (int k = first; k <= last; ++k) {
    u.push_back(time[k] - time[n]);
    y.push_back(radius[k]);
  }
  return ParabolaSlope(u, y, rate);
}

TimeFits FitTimes(const std::vector<double>& time, const std::vector<double>& radius, int n, int half_width) {
  const int cuts = static_cast<int>(time.size());
  TimeFits f;
  if (!std::isfinite(radius[n])) return f;
  // Unbroken runs of cuts with a radius before and after cut n.
  int before = 0, after = 0;
  while (before < 2 * half_width && n - before - 1 >= 0 && std::isfinite(radius[n - before - 1])) ++before;
  while (after < 2 * half_width && n + after + 1 < cuts && std::isfinite(radius[n + after + 1])) ++after;
  // Centred: the same number of cuts on both sides, at most `half_width`.
  const int k = std::min(half_width, std::min(before, after));
  if (k >= 1 && FitRate(time, radius, n - k, n + k, n, &f.centered)) {
    f.has_centered = true;
    f.centered_cuts = 2 * k + 1;
  }
  // One-sided: the side that offers more cuts, the earlier side on a tie.
  if (before >= 1 || after >= 1) {
    const bool backward = before >= after;
    const int first = backward ? n - before : n, last = backward ? n : n + after;
    if (FitRate(time, radius, first, last, n, &f.one_sided)) {
      f.has_one_sided = true;
      f.one_sided_cuts = last - first + 1;
    }
  }
  return f;
}

}  // namespace

Status MeridianTracker::Complete(std::vector<TrackedCut>* cuts) const {
  const TrackerOptions& o = options_;
  const int nt = mesh_.ntheta();
  if (!cuts) return Invalid("no cuts given");
  const int n = static_cast<int>(cuts->size());
  std::vector<double> time(n);
  for (int k = 0; k < n; ++k) {
    const TrackedCut& c = (*cuts)[k];
    if (static_cast<int>(c.front.size()) != nt || static_cast<int>(c.contact.size()) != nt)
      return Invalid("a cut does not come from Detect of this tracker");
    if (k > 0 && !(c.time_s > (*cuts)[k - 1].time_s)) return Invalid("the cuts must be in strictly ascending time");
    time[k] = c.time_s;
  }
  std::vector<double> front_radius(n), contact_radius(n);
  for (int j = 0; j < nt; ++j) {
    // The radii of this column at every cut; NaN where the surface has none.
    for (int k = 0; k < n; ++k) {
      front_radius[k] = (*cuts)[k].front[j].radius_m;
      const ContactPoint& q = (*cuts)[k].contact[j];
      contact_radius[k] = q.status == TrackStatus::bracket_missing ? kNaN : q.radius_m;
    }
    for (int k = 0; k < n; ++k) {
      // ---- the front ----------------------------------------------------------------
      ShockPoint& p = (*cuts)[k].front[j];
      if (std::isfinite(p.radius_m)) {
        const TimeFits f = FitTimes(time, front_radius, k, o.speed_fit_half_width);
        p.has_centered_speed = f.has_centered;
        p.has_one_sided_speed = f.has_one_sided;
        p.centered_cuts = f.centered_cuts;
        p.one_sided_cuts = f.one_sided_cuts;
        p.radial_speed_centered_m_s = f.centered;
        p.radial_speed_one_sided_m_s = f.one_sided;
        const bool speed = f.has_centered || f.has_one_sided;
        if (speed && p.normal_available) p.normal_speed_m_s = (f.has_centered ? f.centered : f.one_sided) * p.normal_r;
        if (!speed && p.status == TrackStatus::resolved) p.status = TrackStatus::speed_unresolved;
        // States in the frame of the normal, admission and the full jump.
        if (p.sides_available && p.normal_available && speed) {
          p.jump_available = true;
          p.upstream_n = Rotate(p.upstream, p.normal_r, p.normal_theta);
          p.downstream_n = Rotate(p.downstream, p.normal_r, p.normal_theta);
          p.upstream_far_n = Rotate(p.upstream_far, p.normal_r, p.normal_theta);
          p.downstream_far_n = Rotate(p.downstream_far, p.normal_r, p.normal_theta);
          p.compression = p.downstream_n.rho / p.upstream_n.rho;
          p.obliquity_rad = Obliquity(p.upstream_n);
          p.mass_jump_speed_m_s = MassJumpSpeed(p.upstream_n, p.downstream_n);
          p.admission = ClassifyFastShock(p.upstream_n, p.downstream_n, p.normal_speed_m_s, o.gamma, o.mu0, o.equality_tolerance);
          p.residual = ComputeJumpResidual(p.upstream_n, p.downstream_n, p.normal_speed_m_s, o.gamma, o.mu0);
          p.residual_far = ComputeJumpResidual(p.upstream_far_n, p.downstream_far_n, p.normal_speed_m_s, o.gamma, o.mu0);
          p.frame_residual = ComputeFrameResidual(p.upstream_n, p.downstream_n, p.normal_speed_m_s, o.gamma, o.mu0);
          p.frame_residual_far = ComputeFrameResidual(p.upstream_far_n, p.downstream_far_n, p.normal_speed_m_s, o.gamma, o.mu0);
          // The ideal jump for the measured upstream state and speed: reported
          // beside the measured downstream state, never in its place.
          const Result<JumpRoot> ideal = SolveFastJump(p.upstream_n, p.normal_speed_m_s, o.gamma, o.mu0);
          if (ideal.ok()) {
            p.ideal_available = true;
            p.ideal_downstream_n = ideal.value().downstream;
          }
        }
        // The second reading (header, SECOND READING).  Nothing above is
        // changed; the downstream state is not used and not replaced.
        if (o.surface_fit_half_angle_rad > 0.0 && p.normal2_available) {
          // A repeated call starts from nothing: no number of an earlier call stays.
          p.normal_speed2_m_s = p.obliquity2_rad = p.compression_jump = kNaN;
          if (!speed) {
            p.second = SecondReading::no_speed;
          } else {
            p.normal_speed2_m_s = (f.has_centered ? f.centered : f.one_sided) * p.normal2_r;
            if (!p.sides_available) {
              p.second = SecondReading::no_sides;
            } else {
              // The upstream state is the FAR fit (DECISIONS.md item 41): the
              // ideal jump needs the upstream pressure itself, and the quiet
              // cells can still hold a remainder of the layer's pressure.
              const JumpState upstream2 = Rotate(p.upstream_far, p.normal2_r, p.normal2_theta);
              p.obliquity2_rad = Obliquity(upstream2);
              const Result<JumpRoot> root = SolveFastJump(upstream2, p.normal_speed2_m_s, o.gamma, o.mu0);
              if (root.ok()) {
                p.compression_jump = root.value().compression;
                p.second = SecondReading::ok;
              } else {
                p.second = SecondReading::no_root;
              }
            }
          }
        }
      }
      // ---- the material boundary ---------------------------------------------------------
      ContactPoint& c = (*cuts)[k].contact[j];
      if (c.status == TrackStatus::resolved) {
        const TimeFits f = FitTimes(time, contact_radius, k, o.speed_fit_half_width);
        c.has_centered_speed = f.has_centered;
        c.has_one_sided_speed = f.has_one_sided;
        c.centered_cuts = f.centered_cuts;
        c.one_sided_cuts = f.one_sided_cuts;
        c.radial_speed_centered_m_s = f.centered;
        c.radial_speed_one_sided_m_s = f.one_sided;
        if (f.has_centered || f.has_one_sided) {
          c.normal_speed_m_s = (f.has_centered ? f.centered : f.one_sided) * c.normal_r;
          c.material_normal_velocity_m_s = c.v_r_m_s * c.normal_r + c.v_theta_m_s * c.normal_theta;
        } else {
          c.status = TrackStatus::speed_unresolved;
        }
      }
    }
  }
  return Status::Ok();
}

double AtFixedAngle(const MeridianMesh& mesh, const std::vector<double>& per_column, const std::vector<bool>& available,
                    double theta_rad) {
  const int nt = mesh.ntheta();
  if (static_cast<int>(per_column.size()) != nt || static_cast<int>(available.size()) != nt || !std::isfinite(theta_rad)) return kNaN;
  if (theta_rad <= mesh.centroid_theta_rad(0)) return available[0] ? per_column[0] : kNaN;
  if (theta_rad >= mesh.centroid_theta_rad(nt - 1)) return available[nt - 1] ? per_column[nt - 1] : kNaN;
  int j = 0;
  while (j + 2 < nt && mesh.centroid_theta_rad(j + 1) <= theta_rad) ++j;
  if (!available[j] || !available[j + 1]) return kNaN;
  const double a = mesh.centroid_theta_rad(j), b = mesh.centroid_theta_rad(j + 1);
  const double w = (theta_rad - a) / (b - a);
  return (1.0 - w) * per_column[j] + w * per_column[j + 1];
}

}  // namespace AMPS::MHD::Analysis
