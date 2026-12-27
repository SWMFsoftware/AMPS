// test_ring_measures.cpp -- the ring measures of the oracle (Part 1) against
// independent evidence.
//
// Oracles:
//   * closed-form antiderivatives written independently in
//     ring_closed_forms.hpp (the oracle itself uses none);
//   * the pressure identities of proposal v3, Section 5:
//         integral of (2/r) dV          = A_r(r_plus) - A_r(r_minus),
//         integral of (cot(theta)/r) dV = A_theta(theta_plus) - A_theta(theta_minus),
//     also through the axis (polar caps);
//   * the generic adaptive integrators of Part 2 (a second code path);
//   * other charts and axes: the polar reflection theta -> pi - theta, the
//     volume by slicing with planes z = const (cylindrical chart), Archimedes'
//     zone area 2 pi r * height, the frustum area, and the divergence theorem
//     V = closed surface integral of ((x - x0).e)(n.e) dA with the Cartesian
//     axis e ROTATED away from the symmetry axis and the azimuthal integral
//     done numerically;
//   * exact zeros of collapsed faces and edges, and refusal of invalid input.
//
// Error metrics are relative to the natural scale: the value itself for a
// positive measure, the integral of the absolute integrand for a signed one.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "amps_mhd_reference/ring_integrals.hpp"
#include "amps_mhd_reference/ring_measures.hpp"
#include "amps_mhd_reference/ring_quadrature.hpp"
#include "geometry_test_support.hpp"
#include "ring_closed_forms.hpp"

namespace ref = AMPS::MHD::Reference;
namespace gt = amhd_geometry_test;

namespace {

constexpr long double kEps = std::numeric_limits<long double>::epsilon();

/// Gate on |quadrature - closed form| / scale.  The oracle's stated accuracy
/// is 1e-15 or better; the gate is ten times tighter, so that the library's
/// 1e-12 comparison has four orders of margin.
constexpr long double kMeasureGate = 1.0e-16L;

/// Rounding allowance of the closed forms themselves (a handful of products,
/// two or three trigonometric values) when the oracle's own error estimate is
/// tested against the observed difference: 8 epsilon of the scale.
constexpr long double kClosedFormRounding = 8.0L;

/// Worst values over a family of cells or faces.
struct Stats {
  long count = 0;
  long double positive = 0.0L;   ///< positive measures and moments: |diff| / value
  long double signed_l1 = 0.0L;  ///< signed integrals: |diff| / integral of |integrand|
  long double means = 0.0L;      ///< volume- or area-weighted means: |diff| / scale
  long double excess = 0.0L;     ///< (|diff| - closed-form rounding) / reported abs_error
  long double reported = 0.0L;   ///< reported abs_error / scale
  void Merge(const Stats& o) {
    count += o.count;
    positive = std::fmax(positive, o.positive);
    signed_l1 = std::fmax(signed_l1, o.signed_l1);
    means = std::fmax(means, o.means);
    excess = std::fmax(excess, o.excess);
    reported = std::fmax(reported, o.reported);
  }
};

void Compare(const ref::Estimate& e, long double exact, long double scale, bool is_signed,
             Stats* s) {
  const long double diff = std::fabs(e.value - exact);
  const long double rel = scale > 0.0L ? diff / scale : (diff == 0.0L ? 0.0L : HUGE_VALL);
  if (is_signed) {
    s->signed_l1 = std::fmax(s->signed_l1, rel);
  } else {
    s->positive = std::fmax(s->positive, rel);
  }
  const long double unexplained = diff - kClosedFormRounding * kEps * scale;
  if (unexplained > 0.0L) {
    s->excess = std::fmax(s->excess, e.abs_error > 0.0L ? unexplained / e.abs_error : HUGE_VALL);
  }
  if (scale > 0.0L) s->reported = std::fmax(s->reported, e.abs_error / scale);
}

void CompareMean(const ref::Estimate& mean, long double exact, long double scale, Stats* s) {
  s->means = std::fmax(s->means, std::fabs(mean.value - exact) / scale);
}

void CompareCell(const ref::RingCell& c, Stats* s) {
  const ref::CellMeasures m = ref::ComputeCellMeasures(c);
  const gt::ClosedCell q = gt::ClosedCellMeasures(c);
  ++s->count;
  Compare(m.volume, q.volume, q.volume, false, s);
  Compare(m.meridian_area, q.meridian_area, q.meridian_area, false, s);
  Compare(m.integral_r, q.integral_r, q.integral_r, false, s);
  Compare(m.integral_theta, q.integral_theta, q.integral_theta, false, s);
  Compare(m.integral_R, q.integral_R, q.integral_R, false, s);
  Compare(m.integral_R2, q.integral_R2, q.integral_R2, false, s);
  Compare(m.integral_r3_over_3, q.integral_r3_over_3, q.integral_r3_over_3, false, s);
  Compare(m.integral_inv_r, q.integral_inv_r, q.integral_inv_r, false, s);
  Compare(m.integral_z, q.integral_z, q.scale_z, true, s);
  Compare(m.integral_minus_cos_theta, q.integral_minus_cos_theta, q.scale_minus_cos_theta, true, s);
  Compare(m.integral_cot_theta_over_r, q.integral_cot_theta_over_r, q.scale_cot_theta_over_r, true,
          s);
  CompareMean(m.mean_r, q.integral_r / q.volume, q.integral_r / q.volume, s);
  CompareMean(m.mean_theta, q.integral_theta / q.volume, q.integral_theta / q.volume, s);
  CompareMean(m.mean_R, q.integral_R / q.volume, q.integral_R / q.volume, s);
  CompareMean(m.mean_R2, q.integral_R2 / q.volume, q.integral_R2 / q.volume, s);
  CompareMean(m.mean_r3_over_3, q.integral_r3_over_3 / q.volume, q.integral_r3_over_3 / q.volume, s);
  CompareMean(m.mean_z, q.integral_z / q.volume, q.scale_z / q.volume, s);
  CompareMean(m.mean_minus_cos_theta, q.integral_minus_cos_theta / q.volume,
              q.scale_minus_cos_theta / q.volume, s);
}

void CompareFace(const ref::FaceMeasures& m, const gt::ClosedFace& q, Stats* s) {
  ++s->count;
  Compare(m.area, q.area, q.area, false, s);
  Compare(m.integral_R, q.integral_R, q.integral_R, false, s);
  Compare(m.integral_r, q.integral_r, q.integral_r, false, s);
  Compare(m.integral_theta, q.integral_theta, q.integral_theta, false, s);
  if (q.area > 0.0L) {
    CompareMean(m.mean_R, q.integral_R / q.area, q.integral_R / q.area, s);
    CompareMean(m.mean_r, q.integral_r / q.area, q.integral_r / q.area, s);
    if (q.integral_theta > 0.0L) {
      CompareMean(m.mean_theta, q.integral_theta / q.area, q.integral_theta / q.area, s);
    }
  }
}

/// All four faces of a cell (angular faces on the axis are tested separately).
void CompareFacesOf(const ref::RingCell& c, Stats* s) {
  for (long double r : {c.r_minus, c.r_plus}) {
    const ref::RadialFace f{r, c.theta_minus, c.theta_plus};
    CompareFace(ref::ComputeRadialFaceMeasures(f), gt::ClosedRadialFace(f), s);
  }
  for (long double theta : {c.theta_minus, c.theta_plus}) {
    if (ref::IsOnAxis(theta)) continue;
    const ref::AngularFace f{theta, c.r_minus, c.r_plus};
    CompareFace(ref::ComputeAngularFaceMeasures(f), gt::ClosedAngularFace(f), s);
    // Ring edges at the two corners of this face.
    for (long double r : {c.r_minus, c.r_plus}) {
      const long double sup = gt::TestSupplement(theta);
      const long double exact = 2.0L * gt::TestPi() * r * std::sin(theta <= sup ? theta : sup);
      Compare(ref::RingLength(r, theta), exact, exact, false, s);
    }
  }
}

void ReportFamily(const std::string& name, const Stats& cells, const Stats& faces) {
  const std::string n = name + " (" + std::to_string(cells.count) + " cells, " +
                        std::to_string(faces.count) + " faces)";
  gt::CheckLE(n + ": cell positive measures and moments vs closed form", cells.positive,
              kMeasureGate, "cell measures vs closed form, rel err (all families)");
  gt::CheckLE(n + ": cell signed moments vs closed form / L1", cells.signed_l1, kMeasureGate,
              "cell signed moments vs closed form / L1 (all families)");
  gt::CheckLE(n + ": cell centroids (means) vs closed form", cells.means, kMeasureGate,
              "cell centroids vs closed form, rel err (all families)");
  gt::CheckLE(n + ": face areas, moments, means and ring lengths vs closed form",
              std::fmax(faces.positive, faces.means), kMeasureGate,
              "face and edge measures vs closed form, rel err (all families)");
  gt::CheckLE(n + ": observed difference beyond closed-form rounding / reported error estimate",
              std::fmax(cells.excess, faces.excess), 1.0L,
              "observed difference beyond closed-form rounding / reported estimate (all families)");
  gt::CheckLE(n + ": reported relative error estimate",
              std::fmax(cells.reported, faces.reported), 1.0e-15L,
              "reported relative error estimate (all families)");
}

// --------------------------------------------------------------------------
// Families of cells
// --------------------------------------------------------------------------

void TestRandomCells() {
  gt::Random rng(20261218ULL);
  Stats cells, faces;
  for (int i = 0; i < 3000; ++i) {
    ref::RingCell c;
    c.r_minus = rng.LogUniform(1.0e-3L, 1.0e11L);
    c.r_plus = c.r_minus * (1.0L + rng.LogUniform(1.0e-6L, 10.0L));
    long double a = rng.Uniform(0.0L, ref::kPi), b = rng.Uniform(0.0L, ref::kPi);
    if (i % 2 == 0) {  // half of the cells use binary64 inputs, as a library mesh would
      c.r_minus = static_cast<double>(c.r_minus);
      c.r_plus = static_cast<double>(c.r_plus);
      a = static_cast<double>(a);
      b = static_cast<double>(b);
    }
    if (a == b) continue;
    c.theta_minus = std::fmin(a, b);
    c.theta_plus = std::fmax(a, b);
    CompareCell(c, &cells);
    CompareFacesOf(c, &faces);
  }
  ReportFamily("random cells, r in [1e-3, 1e11] m, any theta", cells, faces);
}

void TestPolarCaps() {
  gt::Random rng(4242ULL);
  Stats north_cells, north_faces, south_cells, south_faces;
  for (int i = 0; i < 400; ++i) {
    const long double width = rng.LogUniform(1.0e-8L, 3.1L);
    ref::RingCell north;
    north.r_minus = rng.LogUniform(0.1L, 1.0e10L);
    north.r_plus = north.r_minus * (1.0L + rng.LogUniform(1.0e-4L, 3.0L));
    north.theta_minus = 0.0L;
    north.theta_plus = width;
    CompareCell(north, &north_cells);
    CompareFacesOf(north, &north_faces);

    ref::RingCell south = north;
    south.theta_minus = ref::kPi - width;  // rounded; taken as the real number it is
    // The pole itself: alternately the binary64 M_PI and the long double kPi.
    south.theta_plus = i % 2 == 0 ? ref::kSouthPoleColatitude : ref::kPi;
    CompareCell(south, &south_cells);
    CompareFacesOf(south, &south_faces);
  }
  ReportFamily("north polar caps, width 1e-8 .. 3.1 rad", north_cells, north_faces);
  ReportFamily("south polar caps, width 1e-8 .. 3.1 rad", south_cells, south_faces);
}

void TestThinCells() {
  gt::Random rng(777ULL);
  Stats cells, faces;
  for (int i = 0; i < 900; ++i) {
    ref::RingCell c;
    c.r_minus = rng.LogUniform(1.0L, 1.0e10L);
    const long double dtheta = rng.LogUniform(1.0e-13L, 1.0e-6L);
    const long double dr_rel = rng.LogUniform(1.0e-13L, 1.0e-6L);
    switch (i % 3) {
      case 0:  // thin in theta anywhere, ordinary in r
        c.r_plus = c.r_minus * 1.5L;
        c.theta_minus = rng.Uniform(1.0e-3L, 3.14L);
        c.theta_plus = c.theta_minus + dtheta;
        break;
      case 1:  // thin in theta right next to a pole, thin in r as well
        c.r_plus = c.r_minus * (1.0L + dr_rel);
        if (i % 2 == 0) {
          c.theta_minus = rng.LogUniform(1.0e-9L, 1.0e-3L);
          c.theta_plus = c.theta_minus + dtheta;
        } else {
          c.theta_plus = ref::kPi - rng.LogUniform(1.0e-9L, 1.0e-3L);
          c.theta_minus = c.theta_plus - dtheta;
        }
        break;
      default:  // thin in r only
        c.r_plus = c.r_minus * (1.0L + dr_rel);
        c.theta_minus = rng.Uniform(0.0L, 1.5L);
        c.theta_plus = c.theta_minus + rng.Uniform(0.1L, 1.5L);
        break;
    }
    CompareCell(c, &cells);
    CompareFacesOf(c, &faces);
  }
  ReportFamily("very thin cells, relative thickness 1e-13 .. 1e-6", cells, faces);
}

/// Faces of a mesh as a binary64 library would hold them.
std::vector<double> GeometricFaces(double r_min, double r_max, int n) {
  std::vector<double> r(static_cast<std::size_t>(n) + 1);
  for (int i = 0; i <= n; ++i) {
    r[static_cast<std::size_t>(i)] = r_min * std::pow(r_max / r_min, static_cast<double>(i) / n);
  }
  r.front() = r_min;
  r.back() = r_max;
  return r;
}

std::vector<double> UniformThetaFaces(int n) {
  const double pi = static_cast<double>(ref::kSouthPoleColatitude);  // M_PI
  std::vector<double> t(static_cast<std::size_t>(n) + 1);
  for (int j = 0; j <= n; ++j) t[static_cast<std::size_t>(j)] = pi * j / n;
  t.back() = pi;
  return t;
}

void TestStretchedShells() {
  // Solar-wind-like shell, 1.7e9 m .. 3.5e10 m, geometric spacing.
  {
    Stats cells, faces;
    const std::vector<double> r = GeometricFaces(1.7e9, 3.5e10, 256);
    const std::vector<double> t = UniformThetaFaces(32);
    for (std::size_t i = 0; i + 1 < r.size(); ++i) {
      for (std::size_t j = 0; j + 1 < t.size(); ++j) {
        const ref::RingCell c{r[i], r[i + 1], t[j], t[j + 1]};
        CompareCell(c, &cells);
        CompareFacesOf(c, &faces);
      }
    }
    ReportFamily("stretched shell 1.7e9..3.5e10 m, 256 geometric x 32 uniform, every cell", cells,
                 faces);
  }
  {
    Stats cells, faces;
    const std::vector<double> r = GeometricFaces(1.7e9, 3.5e10, 1024);
    const std::vector<double> t = UniformThetaFaces(2048);
    // Both polar caps, their neighbours and the two rows at the equator.
    for (std::size_t j : {std::size_t{0}, std::size_t{1}, std::size_t{1023}, std::size_t{1024},
                          std::size_t{2046}, std::size_t{2047}}) {
      for (std::size_t i = 0; i + 1 < r.size(); ++i) {
        const ref::RingCell c{r[i], r[i + 1], t[j], t[j + 1]};
        CompareCell(c, &cells);
        CompareFacesOf(c, &faces);
      }
    }
    ReportFamily("stretched shell 1.7e9..3.5e10 m, 1024 geometric x 2048 uniform, polar and "
                 "equatorial rows",
                 cells, faces);
  }
  // Unit-scale shell 1 m .. 2 m, uniform spacing.
  {
    Stats cells, faces;
    const std::vector<double> t = UniformThetaFaces(128);
    for (int i = 0; i < 64; ++i) {
      for (std::size_t j = 0; j + 1 < t.size(); ++j) {
        const ref::RingCell c{1.0 + i / 64.0, 1.0 + (i + 1) / 64.0, t[j], t[j + 1]};
        CompareCell(c, &cells);
        CompareFacesOf(c, &faces);
      }
    }
    ReportFamily("unit shell 1..2 m, 64 uniform x 128 uniform, every cell", cells, faces);
  }
}

// --------------------------------------------------------------------------
// Mirror symmetry theta -> pi - theta
// --------------------------------------------------------------------------

void TestMirror() {
  gt::Random rng(31337ULL);
  long double worst_even = 0.0L, worst_odd = 0.0L, worst_cap = 0.0L;
  const auto compare = [](const ref::RingCell& c, const ref::RingCell& mirror, long double* even,
                          long double* odd) {
    const ref::CellMeasures a = ref::ComputeCellMeasures(c), b = ref::ComputeCellMeasures(mirror);
    const gt::ClosedCell q = gt::ClosedCellMeasures(c);
    // Even under the reflection.
    for (const auto& pair : {std::make_pair(a.volume, b.volume),
                             std::make_pair(a.meridian_area, b.meridian_area),
                             std::make_pair(a.integral_r, b.integral_r),
                             std::make_pair(a.integral_R, b.integral_R),
                             std::make_pair(a.integral_R2, b.integral_R2),
                             std::make_pair(a.integral_r3_over_3, b.integral_r3_over_3),
                             std::make_pair(a.integral_inv_r, b.integral_inv_r)}) {
      *even = std::fmax(*even, gt::RelErr(pair.second.value, pair.first.value));
    }
    // Odd under the reflection: z, -cos(theta), cot(theta)/r.
    *odd = std::fmax(*odd, std::fabs(a.integral_z.value + b.integral_z.value) / q.scale_z);
    *odd = std::fmax(*odd, std::fabs(a.integral_minus_cos_theta.value +
                                     b.integral_minus_cos_theta.value) /
                               q.scale_minus_cos_theta);
    *odd = std::fmax(*odd, std::fabs(a.integral_cot_theta_over_r.value +
                                     b.integral_cot_theta_over_r.value) /
                               q.scale_cot_theta_over_r);
    // theta -> pi - theta:  integral of theta dV -> pi V - integral of theta dV.
    *even = std::fmax(*even, std::fabs(a.integral_theta.value + b.integral_theta.value -
                                       gt::TestPi() * a.volume.value) /
                                 (gt::TestPi() * a.volume.value));
    const ref::RadialFace fa{c.r_plus, c.theta_minus, c.theta_plus};
    const ref::RadialFace fb{c.r_plus, mirror.theta_minus, mirror.theta_plus};
    *even = std::fmax(*even, gt::RelErr(ref::ComputeRadialFaceMeasures(fb).area.value,
                                        ref::ComputeRadialFaceMeasures(fa).area.value));
  };
  for (int i = 0; i < 500; ++i) {
    ref::RingCell c;
    c.r_minus = rng.LogUniform(0.5L, 1.0e10L);
    c.r_plus = c.r_minus * (1.0L + rng.LogUniform(1.0e-3L, 3.0L));
    // The mirrored colatitudes pi - theta are rounded to long double (absolute
    // rounding 1.1e-19 rad).  With widths and pole distances >= 1e-2 rad that
    // rounding changes a measure by < 3e-17 relative; thinner cells would only
    // test the representability of the mirrored input, not the oracle.
    const long double lo = rng.Uniform(1.0e-2L, 2.9L);
    const long double hi = lo + rng.Uniform(1.0e-2L, ref::kPi - 1.0e-2L - lo);
    c.theta_minus = lo;
    c.theta_plus = hi;
    ref::RingCell mirror = c;
    mirror.theta_minus = ref::kPi - hi;
    mirror.theta_plus = ref::kPi - lo;
    compare(c, mirror, &worst_even, &worst_odd);

    // Polar caps mirror exactly at the pole end: [0, w] <-> [pi - w, pi].
    ref::RingCell cap = c;
    cap.theta_minus = 0.0L;
    cap.theta_plus = lo;
    ref::RingCell cap_mirror = cap;
    cap_mirror.theta_minus = ref::kPi - lo;
    cap_mirror.theta_plus = ref::kSouthPoleColatitude;
    long double cap_odd = 0.0L;
    compare(cap, cap_mirror, &worst_cap, &cap_odd);
    worst_cap = std::fmax(worst_cap, cap_odd);
  }
  gt::CheckLE("mirrored cells (500): even measures agree", worst_even, kMeasureGate,
              "mirror theta -> pi - theta, relative mismatch");
  gt::CheckLE("mirrored cells (500): odd moments change sign", worst_odd, kMeasureGate,
              "mirror theta -> pi - theta, relative mismatch");
  gt::CheckLE("mirrored polar caps (500): north cap [0,w] equals south cap [pi-w,pi]", worst_cap,
              kMeasureGate, "mirror theta -> pi - theta, relative mismatch");
}

// --------------------------------------------------------------------------
// Exact zeros and the pole convention
// --------------------------------------------------------------------------

void TestExactZeros() {
  const double m_pi = static_cast<double>(ref::kSouthPoleColatitude);
  gt::Check(m_pi == 3.141592653589793 && ref::IsSouthPole(m_pi) && ref::IsSouthPole(ref::kPi) &&
                ref::IsOnAxis(0.0L) && ref::IsOnAxis(m_pi),
            "pole convention: 0, binary64 M_PI and kPi are on the axis");
  const double below = std::nextafter(m_pi, 0.0);
  gt::Check(!ref::IsOnAxis(below) && !ref::IsOnAxis(1.0e-300L) &&
                !ref::IsOnAxis(std::nextafter(ref::kSouthPoleColatitude, 0.0L)),
            "pole convention: the neighbours of M_PI and of 0 are NOT on the axis");

  bool zeros = true;
  for (long double theta : {0.0L, static_cast<long double>(m_pi), ref::kPi}) {
    const ref::FaceMeasures f = ref::ComputeAngularFaceMeasures(ref::AngularFace{theta, 1.7e9L, 3.5e10L});
    zeros = zeros && f.collapsed && f.area.value == 0.0L && f.area.abs_error == 0.0L &&
            f.integral_R.value == 0.0L && f.integral_r.value == 0.0L &&
            f.integral_theta.value == 0.0L && f.mean_R.value == 0.0L &&
            f.mean_theta.value == theta;
    // Limit of the area-weighted mean radius: (2/3)(r+^3 - r-^3)/(r+^2 - r-^2).
    const gt::RadialIntegrals r = gt::ClosedRadialIntegrals(1.7e9L, 3.5e10L);
    zeros = zeros && gt::RelErr(f.mean_r.value, (2.0L / 3.0L) * r.d3 / r.d2) < kMeasureGate;
    const ref::Estimate ring = ref::RingLength(2.0L, theta);
    zeros = zeros && ring.value == 0.0L && ring.abs_error == 0.0L;
    int calls = 0;
    const ref::QuadratureResult q = ref::IntegrateAngularFace(
        ref::AngularFace{theta, 1.0L, 2.0L}, ref::PointField([&calls](const ref::MeridianPoint&) {
          ++calls;
          return 1.0L;
        }));
    zeros = zeros && q.converged() && q.value == 0.0L && q.abs_error == 0.0L && calls == 0;
    const ref::MeridianPoint p = ref::MakeMeridianPoint(3.0L, theta);
    zeros = zeros && p.sin_theta == 0.0L && p.R == 0.0L && std::fabs(p.cos_theta) == 1.0L;
  }
  gt::Check(zeros, "collapsed angular faces and axis ring edges are exactly 0.0 (both poles), "
                   "means are the documented limits, f is not evaluated");

  // Just off the pole the measures are small but not zero, and accurate.
  const ref::FaceMeasures near = ref::ComputeAngularFaceMeasures(ref::AngularFace{below, 1.0L, 2.0L});
  const gt::ClosedFace near_exact = gt::ClosedAngularFace(ref::AngularFace{below, 1.0L, 2.0L});
  gt::Check(!near.collapsed && near.area.value > 0.0L, "angular face one binary64 step from M_PI is not collapsed",
            "area " + gt::Sci(near.area.value) + " m^2");
  gt::CheckLE("angular face one binary64 step from M_PI: area vs closed form",
              gt::RelErr(near.area.value, near_exact.area), kMeasureGate);

  // The second word of pi used by the oracle, against the C library: next to
  // the south pole sin(theta) = sin(pi - theta) = pi - theta to 1e-32.
  long double worst = 0.0L;
  long double theta = std::nextafter(ref::kSouthPoleColatitude, 0.0L);
  for (int i = 0; i < 200; ++i) {
    worst = std::fmax(worst, gt::RelErr(ref::ColatitudeSupplement(theta), std::asin(std::sin(theta))));
    theta -= (ref::kPi - theta) * 0.37L;  // geometric walk away from the pole down to ~1e-16 * 1.37^200
    if (theta < 2.6L) break;
  }
  gt::CheckLE("ColatitudeSupplement (two-word pi) vs asin(sin(theta)) of the C library", worst,
              4.0L * kEps, "two-word pi vs C library, relative mismatch of pi - theta");
}

// --------------------------------------------------------------------------
// Pressure identities (Section 5)
// --------------------------------------------------------------------------

struct IdentityStats {
  long double radial_operands = 0.0L;   ///< |2 int(1/r) - dA_r| / (A_r+ + A_r-)
  long double angular_operands = 0.0L;  ///< |int(cot/r) - dA_theta| / (A_theta+ + A_theta-)
  long double radial_integral = 0.0L;   ///< same, relative to the integral (thick cells only)
  long double angular_integral = 0.0L;
  long count = 0;
};

void PressureIdentity(const ref::RingCell& c, bool thick, IdentityStats* s) {
  const ref::CellMeasures m = ref::ComputeCellMeasures(c);
  const long double ar_plus = ref::ComputeRadialFaceMeasures({c.r_plus, c.theta_minus, c.theta_plus}).area.value;
  const long double ar_minus = ref::ComputeRadialFaceMeasures({c.r_minus, c.theta_minus, c.theta_plus}).area.value;
  const long double at_plus = ref::ComputeAngularFaceMeasures({c.theta_plus, c.r_minus, c.r_plus}).area.value;
  const long double at_minus = ref::ComputeAngularFaceMeasures({c.theta_minus, c.r_minus, c.r_plus}).area.value;
  const long double radial = std::fabs(2.0L * m.integral_inv_r.value - (ar_plus - ar_minus));
  const long double angular = std::fabs(m.integral_cot_theta_over_r.value - (at_plus - at_minus));
  ++s->count;
  s->radial_operands = std::fmax(s->radial_operands, radial / (ar_plus + ar_minus));
  s->angular_operands = std::fmax(s->angular_operands, angular / (at_plus + at_minus));
  if (thick) {
    s->radial_integral = std::fmax(s->radial_integral, radial / (2.0L * m.integral_inv_r.value));
    // Relative to the L1 norm of cot(theta)/r, which bounds |integral|.
    const gt::ClosedCell q = gt::ClosedCellMeasures(c);
    s->angular_integral = std::fmax(s->angular_integral, angular / q.scale_cot_theta_over_r);
  }
}

void TestPressureIdentities() {
  gt::Random rng(1905ULL);
  IdentityStats general, caps, thin;
  for (int i = 0; i < 2000; ++i) {
    ref::RingCell c;
    c.r_minus = rng.LogUniform(1.0e-2L, 1.0e11L);
    c.r_plus = c.r_minus * (1.0L + rng.LogUniform(1.0e-2L, 10.0L));
    c.theta_minus = rng.Uniform(0.0L, 3.0L);
    c.theta_plus = c.theta_minus + rng.Uniform(1.0e-2L, ref::kPi - c.theta_minus);
    if (c.theta_plus > ref::kPi) c.theta_plus = ref::kPi;
    PressureIdentity(c, true, &general);

    ref::RingCell cap = c;  // alternate north and south caps
    const long double width = rng.LogUniform(1.0e-6L, 3.0L);
    if (i % 2 == 0) {
      cap.theta_minus = 0.0L;
      cap.theta_plus = width;
    } else {
      cap.theta_minus = ref::kPi - width;
      cap.theta_plus = ref::kSouthPoleColatitude;
    }
    PressureIdentity(cap, width > 1.0e-2L, &caps);

    ref::RingCell slab = c;  // thin in both directions: only the operand scale is meaningful
    slab.r_plus = slab.r_minus * (1.0L + rng.LogUniform(1.0e-12L, 1.0e-6L));
    slab.theta_plus = slab.theta_minus + rng.LogUniform(1.0e-12L, 1.0e-6L);
    PressureIdentity(slab, false, &thin);
  }
  const char* metric_operands = "pressure identities, mismatch / summed operands";
  const char* metric_integral = "pressure identities, mismatch / integral (thick cells)";
  gt::CheckLE("pressure identity int(2/r)dV = dA_r, general cells (2000), / operands",
              general.radial_operands, kMeasureGate, metric_operands);
  gt::CheckLE("pressure identity int(cot/r)dV = dA_theta, general cells (2000), / operands",
              general.angular_operands, kMeasureGate, metric_operands);
  gt::CheckLE("pressure identity int(2/r)dV = dA_r, general cells, / integral",
              general.radial_integral, 1.0e-15L, metric_integral);
  gt::CheckLE("pressure identity int(cot/r)dV = dA_theta, general cells, / L1 of the integrand",
              general.angular_integral, 1.0e-15L, metric_integral);
  gt::CheckLE("pressure identity int(2/r)dV = dA_r, polar caps at both poles (2000), / operands",
              caps.radial_operands, kMeasureGate, metric_operands);
  gt::CheckLE("pressure identity int(cot/r)dV = dA_theta through the axis, polar caps (2000), / operands",
              caps.angular_operands, kMeasureGate, metric_operands);
  gt::CheckLE("pressure identity int(2/r)dV = dA_r, polar caps, / integral", caps.radial_integral,
              1.0e-15L, metric_integral);
  gt::CheckLE("pressure identity int(cot/r)dV = dA_theta, polar caps, / L1 of the integrand",
              caps.angular_integral, 1.0e-15L, metric_integral);
  gt::CheckLE("pressure identity int(2/r)dV = dA_r, thin cells (2000), / operands",
              thin.radial_operands, kMeasureGate, metric_operands);
  gt::CheckLE("pressure identity int(cot/r)dV = dA_theta, thin cells (2000), / operands",
              thin.angular_operands, kMeasureGate, metric_operands);
}

// --------------------------------------------------------------------------
// Part 1 against the generic adaptive integrators of Part 2
// --------------------------------------------------------------------------

void TestAgainstGenericIntegrators() {
  const double m_pi = static_cast<double>(ref::kSouthPoleColatitude);
  const ref::RingCell cells[] = {
      {1.0L, 2.0L, 0.3L, 1.1L},                       // ordinary
      {1.0L, 2.0L, 0.0L, 0.05L},                      // north cap
      {1.7e9L, 3.5e10L, 3.0L, m_pi},                  // south cap, one cell across the whole shell
      {1.7e9L, 1.72e9L, 1.5L, 1.6L},                  // straddles the equator
      {5.0L, 5.0L * (1.0L + 1.0e-9L), 2.0L, 2.0L + 1.0e-9L},  // thin
      {0.5L, 40.0L, 0.0L, m_pi},                      // one cell = the whole shell
  };
  ref::QuadratureControl control;
  control.rel_tol = 0.0L;
  control.rel_tol_l1 = 1.0e-17L;
  ref::QuadratureControl open_control = control;
  open_control.sample_limits = false;
  long double worst = 0.0L;
  bool all_converged = true;
  for (const ref::RingCell& c : cells) {
    const ref::CellMeasures m = ref::ComputeCellMeasures(c);
    struct Item {
      ref::Estimate part1;
      ref::QuadratureResult part2;
    };
    const auto volume = [&](const ref::PointField& f) { return ref::IntegrateCellVolume(c, f, control); };
    const Item items[] = {
        {m.volume, volume([](const ref::MeridianPoint&) { return 1.0L; })},
        {m.integral_r, ref::IntegrateCellVolume(
                           c, ref::ScalarField([](long double r, long double) { return r; }), control)},
        {m.integral_theta,
         ref::IntegrateCellVolume(
             c, ref::ScalarField([](long double, long double theta) { return theta; }), control)},
        {m.integral_R, volume([](const ref::MeridianPoint& p) { return p.R; })},
        {m.integral_z, volume([](const ref::MeridianPoint& p) { return p.z; })},
        {m.integral_R2, volume([](const ref::MeridianPoint& p) { return p.R * p.R; })},
        {m.integral_r3_over_3, volume([](const ref::MeridianPoint& p) { return p.r * p.r * p.r / 3.0L; })},
        {m.integral_minus_cos_theta, volume([](const ref::MeridianPoint& p) { return -p.cos_theta; })},
        {m.integral_inv_r, volume([](const ref::MeridianPoint& p) { return 1.0L / p.r; })},
        {m.integral_cot_theta_over_r,
         // Unbounded on the axis: integrate up to, not at, the cell sides.
         ref::IntegrateCellVolume(
             c, ref::PointField([](const ref::MeridianPoint& p) { return p.cos_theta / (p.sin_theta * p.r); }),
             open_control)},
        {m.meridian_area,
         ref::IntegrateMeridianSection(
             c, ref::PointField([](const ref::MeridianPoint&) { return 1.0L; }), control)},
    };
    for (const Item& it : items) {
      all_converged = all_converged && it.part2.converged();
      worst = std::fmax(worst, std::fabs(it.part1.value - it.part2.estimate) / it.part2.l1);
    }
  }
  gt::Check(all_converged, "generic integrators converge at 1e-17 of L1 on the Part 1 integrands (6 cells x 11)");
  gt::CheckLE("Part 1 measures vs Part 2 adaptive integrators (6 cells x 11 integrals), / L1", worst,
              kMeasureGate, "Part 1 vs Part 2 code paths, mismatch / L1");
}

// --------------------------------------------------------------------------
// Other charts and rotated axes
// --------------------------------------------------------------------------

/// sin and cos of a colatitude from the test's own pole and equator distances.
void TestTrig(long double theta, long double* sine, long double* cosine) {
  const long double sup = gt::TestSupplement(theta);
  *sine = std::sin(theta <= sup ? theta : sup);
  *cosine = std::sin(gt::TestLatitude(theta));
}

/// Interval [lo, hi] of R^2 occupied by the cell at height z in the
/// cylindrical chart (R, z); returns false if the slice is empty.  The cell is
/// { r_minus^2 <= R^2 + z^2 <= r_plus^2, theta_minus <= atan2(R, z) <= theta_plus }.
bool SliceOfCell(const ref::RingCell& c, long double z, long double* lo, long double* hi) {
  *lo = std::fmax(0.0L, c.r_minus * c.r_minus - z * z);
  *hi = c.r_plus * c.r_plus - z * z;
  if (!(*hi > 0.0L)) return false;
  long double sin_m, cos_m, sin_p, cos_p;
  TestTrig(c.theta_minus, &sin_m, &cos_m);
  TestTrig(c.theta_plus, &sin_p, &cos_p);
  if (c.theta_minus != 0.0L) {  // constraint theta >= theta_minus
    const long double tan2 = (sin_m / cos_m) * (sin_m / cos_m);
    if (z > 0.0L) {
      if (!(cos_m > 0.0L)) return false;          // the cone lies below the plane z = 0
      *lo = std::fmax(*lo, z * z * tan2);         // R >= z tan(theta_minus)
    } else if (cos_m < 0.0L) {
      *hi = std::fmin(*hi, z * z * tan2);         // R <= |z| tan(pi - theta_minus)
    }
  }
  if (!ref::IsSouthPole(c.theta_plus)) {  // constraint theta <= theta_plus
    const long double tan2 = (sin_p / cos_p) * (sin_p / cos_p);
    if (z > 0.0L) {
      if (cos_p > 0.0L) *hi = std::fmin(*hi, z * z * tan2);  // R <= z tan(theta_plus)
    } else {
      if (!(cos_p < 0.0L)) return false;          // the cone lies above the plane z = 0
      *lo = std::fmax(*lo, z * z * tan2);         // R >= |z| tan(pi - theta_plus)
    }
  }
  return *hi > *lo;
}

/// Heights at which the slice changes its analytic form: the four corners,
/// the tangent planes of the two spheres and the equatorial plane.
std::vector<long double> SliceBreakpoints(const ref::RingCell& c) {
  long double sin_m, cos_m, sin_p, cos_p;
  TestTrig(c.theta_minus, &sin_m, &cos_m);
  TestTrig(c.theta_plus, &sin_p, &cos_p);
  std::vector<long double> z = {-c.r_plus,          -c.r_minus,         0.0L,
                                c.r_minus,          c.r_plus,           c.r_minus * cos_m,
                                c.r_plus * cos_m,   c.r_minus * cos_p,  c.r_plus * cos_p};
  std::sort(z.begin(), z.end());
  return z;
}

/// Volume and meridian area of the cell by slicing with planes z = const:
/// V = integral of pi (R_out^2 - R_in^2) dz, A_phi = integral of (R_out - R_in) dz.
void SliceIntegrals(const ref::RingCell& c, long double* volume, long double* meridian_area,
                    bool* converged) {
  const std::vector<long double> z = SliceBreakpoints(c);
  ref::QuadratureControl control;
  control.rel_tol = 0.0L;
  control.rel_tol_l1 = 1.0e-16L;
  control.abs_tol = 1.0e-17L * c.r_plus * c.r_plus * c.r_plus;  // pieces of negligible size
  ref::QuadratureControl area_control = control;
  area_control.rel_tol_l1 = 1.0e-14L;  // square-root end-point singularities at tangent planes
  area_control.abs_tol = 1.0e-15L * c.r_plus * c.r_plus;
  long double v = 0.0L, a = 0.0L;
  *converged = true;
  for (std::size_t i = 0; i + 1 < z.size(); ++i) {
    if (!(z[i + 1] > z[i])) continue;
    const ref::QuadratureResult qv = ref::Integrate1D(
        [&c](long double h) {
          long double lo, hi;
          return SliceOfCell(c, h, &lo, &hi) ? gt::TestPi() * (hi - lo) : 0.0L;
        },
        z[i], z[i + 1], control);
    const ref::QuadratureResult qa = ref::Integrate1D(
        [&c](long double h) {
          long double lo, hi;
          return SliceOfCell(c, h, &lo, &hi) ? std::sqrt(hi) - std::sqrt(lo) : 0.0L;
        },
        z[i], z[i + 1], area_control);
    *converged = *converged && qv.converged() && qa.converged();
    v += qv.estimate;
    a += qa.estimate;
  }
  *volume = v;
  *meridian_area = a;
}

/// Volume by the divergence theorem with a rotated Cartesian axis:
///     V = closed surface integral of ((x - x0).e) (n.e) dA,
/// e = sin(beta) x_hat + cos(beta) z_hat, x0 = z0 z_hat.  The integrand is
/// not axisymmetric; the azimuthal integral is done with the n_phi-point
/// periodic trapezoid rule, which is exact for the degree-2 trigonometric
/// polynomial that appears.  Returns the sum of the absolute operands too.
void RotatedAxisVolume(const ref::RingCell& c, long double beta, long double z0, int n_phi,
                       long double* volume, long double* operands, bool* converged) {
  ref::QuadratureControl control;
  control.rel_tol = 0.0L;
  control.rel_tol_l1 = 1.0e-17L;
  const long double sb = std::sin(beta), cb = std::cos(beta);
  *volume = 0.0L;
  *operands = 0.0L;
  *converged = true;
  for (int k = 0; k < n_phi; ++k) {
    const long double cphi = std::cos(ref::kTwoPi * k / n_phi);
    // (x - x0).e at azimuth phi_k and the normal component n.e for a normal
    // with cylindrical components (n_R, n_z); 1/n_phi replaces dphi/(2 pi).
    const auto integrand = [&](const ref::MeridianPoint& p, long double n_R, long double n_z) {
      return (p.R * cphi * sb + (p.z - z0) * cb) * (n_R * cphi * sb + n_z * cb) / n_phi;
    };
    const auto add = [&](const ref::QuadratureResult& q, long double sign) {
      *converged = *converged && q.converged();
      *volume += sign * q.estimate;
      *operands += q.l1;
    };
    // Radial faces: outward normal +r_hat at r_plus, -r_hat at r_minus;
    // r_hat = (sin theta, cos theta) in (R, z).
    for (int side = 0; side < 2; ++side) {
      const ref::RadialFace f{side == 1 ? c.r_plus : c.r_minus, c.theta_minus, c.theta_plus};
      add(ref::IntegrateRadialFace(f, ref::PointField([&](const ref::MeridianPoint& p) {
                                     return integrand(p, p.sin_theta, p.cos_theta);
                                   }),
                                   control),
          side == 1 ? 1.0L : -1.0L);
    }
    // Angular faces: outward normal +theta_hat at theta_plus, -theta_hat at
    // theta_minus; theta_hat = (cos theta, -sin theta) in (R, z).
    for (int side = 0; side < 2; ++side) {
      const ref::AngularFace f{side == 1 ? c.theta_plus : c.theta_minus, c.r_minus, c.r_plus};
      add(ref::IntegrateAngularFace(f, ref::PointField([&](const ref::MeridianPoint& p) {
                                      return integrand(p, p.cos_theta, -p.sin_theta);
                                    }),
                                    control),
          side == 1 ? 1.0L : -1.0L);
    }
  }
}

void TestOtherChartsAndAxes() {
  gt::Random rng(271828ULL);
  long double worst_slice_volume = 0.0L, worst_slice_area = 0.0L, worst_zone = 0.0L,
              worst_frustum = 0.0L, worst_rotated = 0.0L;
  bool all_converged = true;
  for (int i = 0; i < 120; ++i) {
    ref::RingCell c;
    c.r_minus = rng.Uniform(0.5L, 2.0L);
    c.r_plus = c.r_minus * rng.Uniform(1.05L, 3.0L);
    c.theta_minus = rng.Uniform(0.0L, 2.9L);
    c.theta_plus = c.theta_minus + rng.Uniform(0.05L, ref::kPi - 0.05L - c.theta_minus);
    if (i % 5 == 0) c.theta_minus = 0.0L;                       // north cap
    if (i % 5 == 1) c.theta_plus = ref::kSouthPoleColatitude;   // south cap
    if (i % 20 == 2) {                                          // the whole shell as one cell
      c.theta_minus = 0.0L;
      c.theta_plus = ref::kSouthPoleColatitude;
    }
    const ref::CellMeasures m = ref::ComputeCellMeasures(c);

    // Cylindrical chart: slices z = const.
    long double v = 0.0L, a = 0.0L;
    bool ok = false;
    SliceIntegrals(c, &v, &a, &ok);
    all_converged = all_converged && ok;
    worst_slice_volume = std::fmax(worst_slice_volume, gt::RelErr(m.volume.value, v));
    worst_slice_area = std::fmax(worst_slice_area, gt::RelErr(m.meridian_area.value, a));

    // Archimedes: a spherical zone has area 2 pi r * (its height along the axis).
    long double sin_m, cos_m, sin_p, cos_p;
    TestTrig(c.theta_minus, &sin_m, &cos_m);
    TestTrig(c.theta_plus, &sin_p, &cos_p);
    const long double zone = 2.0L * gt::TestPi() * c.r_plus * (c.r_plus * cos_m - c.r_plus * cos_p);
    worst_zone = std::fmax(
        worst_zone,
        gt::RelErr(ref::ComputeRadialFaceMeasures({c.r_plus, c.theta_minus, c.theta_plus}).area.value, zone));
    // Frustum of a cone: lateral area = pi (R_1 + R_2) * slant length.
    if (!ref::IsOnAxis(c.theta_plus)) {
      const long double frustum =
          gt::TestPi() * (c.r_minus * sin_p + c.r_plus * sin_p) * (c.r_plus - c.r_minus);
      worst_frustum = std::fmax(
          worst_frustum,
          gt::RelErr(ref::ComputeAngularFaceMeasures({c.theta_plus, c.r_minus, c.r_plus}).area.value,
                     frustum));
    }

    // Divergence theorem with the Cartesian axis rotated by beta and the
    // origin shifted along the symmetry axis.
    const long double beta = rng.Uniform(0.0L, ref::kPi);
    const long double z0 = rng.Uniform(-2.0L, 2.0L) * c.r_plus;
    long double v_rot = 0.0L, operands = 0.0L;
    RotatedAxisVolume(c, beta, z0, 8, &v_rot, &operands, &ok);
    all_converged = all_converged && ok;
    worst_rotated = std::fmax(worst_rotated, std::fabs(v_rot - m.volume.value) / operands);
  }
  gt::Check(all_converged, "other charts: every slice and surface integral converged (120 cells)");
  gt::CheckLE("volume by slicing with planes z = const (cylindrical chart), 120 cells incl. caps",
              worst_slice_volume, 1.0e-15L, "other chart: slice volume vs oracle, rel err");
  gt::CheckLE("meridian area by slicing with lines z = const (cylindrical chart), 120 cells",
              worst_slice_area, 1.0e-13L, "other chart: slice meridian area vs oracle, rel err");
  gt::CheckLE("radial face area = 2 pi r * axial height (Archimedes), 120 faces", worst_zone,
              1.0e-15L, "other chart: Archimedes zone and frustum areas, rel err");
  gt::CheckLE("angular face area = pi (R1 + R2) * slant length (frustum), 120 faces", worst_frustum,
              1.0e-15L, "other chart: Archimedes zone and frustum areas, rel err");
  gt::CheckLE("volume = surface integral of ((x-x0).e)(n.e) dA with rotated axis e, 120 cells, / operands",
              worst_rotated, 1.0e-15L, "rotated-axis divergence theorem, mismatch / summed operands");
}

// --------------------------------------------------------------------------
// Refusal of invalid input
// --------------------------------------------------------------------------

void TestInvalidInput() {
  const long double nan = std::numeric_limits<long double>::quiet_NaN();
  const long double inf = std::numeric_limits<long double>::infinity();
  const ref::ErrorKind bad = ref::ErrorKind::kInvalidInput;
  GEOM_EXPECT_THROW(ref::ComputeCellMeasures({0.0L, 1.0L, 0.1L, 0.2L}), bad, "cell with r_minus = 0 refused");
  GEOM_EXPECT_THROW(ref::ComputeCellMeasures({2.0L, 1.0L, 0.1L, 0.2L}), bad, "cell with r_plus < r_minus refused");
  GEOM_EXPECT_THROW(ref::ComputeCellMeasures({1.0L, 1.0L, 0.1L, 0.2L}), bad, "cell with zero radial width refused");
  GEOM_EXPECT_THROW(ref::ComputeCellMeasures({1.0L, 2.0L, 0.2L, 0.2L}), bad, "cell with zero angular width refused");
  GEOM_EXPECT_THROW(ref::ComputeCellMeasures({1.0L, 2.0L, 0.3L, 0.2L}), bad, "cell with theta_plus < theta_minus refused");
  GEOM_EXPECT_THROW(ref::ComputeCellMeasures({1.0L, 2.0L, -0.1L, 0.2L}), bad, "cell with negative colatitude refused");
  GEOM_EXPECT_THROW(ref::ComputeCellMeasures({1.0L, 2.0L, 0.1L, 3.2L}), bad, "cell with colatitude > pi refused");
  GEOM_EXPECT_THROW(ref::ComputeCellMeasures({1.0L, 2.0L, ref::kSouthPoleColatitude, ref::kPi}), bad,
                    "cell with both colatitudes on the south pole refused");
  GEOM_EXPECT_THROW(ref::ComputeCellMeasures({1.0L, inf, 0.1L, 0.2L}), bad, "cell with infinite radius refused");
  GEOM_EXPECT_THROW(ref::ComputeCellMeasures({1.0L, 2.0L, nan, 0.2L}), bad, "cell with NaN colatitude refused");
  GEOM_EXPECT_THROW(ref::ComputeRadialFaceMeasures({0.0L, 0.1L, 0.2L}), bad, "radial face at r = 0 refused");
  GEOM_EXPECT_THROW(ref::ComputeRadialFaceMeasures({1.0L, 0.2L, 0.1L}), bad, "radial face with reversed colatitudes refused");
  GEOM_EXPECT_THROW(ref::ComputeAngularFaceMeasures({4.0L, 1.0L, 2.0L}), bad, "angular face with colatitude > pi refused");
  GEOM_EXPECT_THROW(ref::ComputeAngularFaceMeasures({1.0L, 2.0L, 1.0L}), bad, "angular face with reversed radii refused");
  GEOM_EXPECT_THROW(ref::RingLength(-1.0L, 0.5L), bad, "ring edge with negative radius refused");
  GEOM_EXPECT_THROW(ref::RingLength(1.0L, nan), bad, "ring edge with NaN colatitude refused");
  GEOM_EXPECT_THROW(ref::ColatitudeSupplement(-1.0e-30L), bad, "supplement of a negative colatitude refused");
  GEOM_EXPECT_THROW(ref::MakeMeridianPoint(-1.0L, 0.5L), bad, "meridian point with negative radius refused");
}

}  // namespace

int main() {
  TestRandomCells();
  TestPolarCaps();
  TestThinCells();
  TestStretchedShells();
  TestMirror();
  TestExactZeros();
  TestPressureIdentities();
  TestAgainstGenericIntegrators();
  TestOtherChartsAndAxes();
  TestInvalidInput();
  return gt::Finish("geometry.ring_measures");
}
