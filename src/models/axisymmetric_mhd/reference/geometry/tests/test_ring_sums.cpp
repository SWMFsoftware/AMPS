// test_ring_sums.cpp -- sums of the oracle's ring measures over tilings.
//
// Oracles (proposal v3, Section 11 row "Ring geometry": "Sum to analytic
// solid angle and volume"):
//   * a full shell tiled by ring cells, both polar caps included:
//         sum of volumes                 = 4 pi (r_max^3 - r_min^3)/3,
//         sum of radial face areas at r  = 4 pi r^2  (solid angle 4 pi),
//         sums of the volume moments     = their elementary full-shell values;
//   * a hemisphere and partial colatitude sectors [theta_a, theta_b]:
//         solid angle 2 pi (cos theta_a - cos theta_b), evaluated for the
//         bounds that the mesh actually holds;
//   * the moments that are odd under theta -> pi - theta sum to zero over a
//     full shell (relative to the integral of their absolute integrands).
// The meshes are built in binary64, as a library would build them: uniform
// and geometric radial spacing, uniform colatitude spacing with the last
// face equal to M_PI.  Sums are compensated (Neumaier).

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "amps_mhd_reference/ring_measures.hpp"
#include "geometry_test_support.hpp"
#include "ring_closed_forms.hpp"

namespace ref = AMPS::MHD::Reference;
namespace gt = amhd_geometry_test;

namespace {

/// Gate on the relative error of a sum.  The brief asks for 1e-14 or better;
/// the gate is set a hundred times tighter.
constexpr long double kSumGate = 1.0e-16L;

/// Neumaier-compensated accumulator (test-local).
class Sum {
 public:
  void Add(long double v) {
    const long double t = sum_ + v;
    comp_ += std::fabs(sum_) >= std::fabs(v) ? (sum_ - t) + v : (v - t) + sum_;
    sum_ = t;
  }
  long double Value() const { return sum_ + comp_; }

 private:
  long double sum_ = 0.0L, comp_ = 0.0L;
};

std::vector<double> UniformFaces(double a, double b, int n) {
  std::vector<double> x(static_cast<std::size_t>(n) + 1);
  for (int i = 0; i <= n; ++i) x[static_cast<std::size_t>(i)] = a + (b - a) * i / n;
  x.front() = a;
  x.back() = b;
  return x;
}

std::vector<double> GeometricFaces(double a, double b, int n) {
  std::vector<double> x(static_cast<std::size_t>(n) + 1);
  for (int i = 0; i <= n; ++i) {
    x[static_cast<std::size_t>(i)] = a * std::pow(b / a, static_cast<double>(i) / n);
  }
  x.front() = a;
  x.back() = b;
  return x;
}

/// Sums over the tiling r[] x t[] and comparison with the analytic values of
/// the sector [t.front(), t.back()] of the shell [r.front(), r.back()].
void CheckTiling(const std::string& name, const std::vector<double>& r,
                 const std::vector<double>& t) {
  const long double pi = gt::TestPi();
  const long double theta_a = t.front(), theta_b = t.back();
  const bool full_shell = theta_a == 0.0L && ref::IsSouthPole(theta_b);
  // Analytic sector integrals for the bounds actually held by the mesh.
  const gt::AngularIntegrals sector = gt::ClosedAngularIntegrals(theta_a, theta_b);
  const gt::RadialIntegrals shell = gt::ClosedRadialIntegrals(r.front(), r.back());
  const long double solid_angle = 2.0L * pi * sector.sin1;  // 4 pi for the full shell

  Sum volume, meridian, int_r, int_theta, int_R, int_R2, int_r3, int_inv_r;
  Sum int_z, int_mcos, int_cot;
  for (std::size_t i = 0; i + 1 < r.size(); ++i) {
    for (std::size_t j = 0; j + 1 < t.size(); ++j) {
      const ref::CellMeasures m = ref::ComputeCellMeasures({r[i], r[i + 1], t[j], t[j + 1]});
      volume.Add(m.volume.value);
      meridian.Add(m.meridian_area.value);
      int_r.Add(m.integral_r.value);
      int_theta.Add(m.integral_theta.value);
      int_R.Add(m.integral_R.value);
      int_R2.Add(m.integral_R2.value);
      int_r3.Add(m.integral_r3_over_3.value);
      int_inv_r.Add(m.integral_inv_r.value);
      int_z.Add(m.integral_z.value);
      int_mcos.Add(m.integral_minus_cos_theta.value);
      int_cot.Add(m.integral_cot_theta_over_r.value);
    }
  }
  const std::string tag = name + " [" + std::to_string(r.size() - 1) + " x " +
                          std::to_string(t.size() - 1) + " cells]";
  const char* metric = "sums over tilings vs analytic solid angle, volume and moments, rel err";
  if (full_shell) {
    // The full solid angle from the closed form must itself be 4 pi.
    gt::CheckLE(tag + ": analytic solid angle of the mesh bounds is 4 pi",
                gt::RelErr(solid_angle, 4.0L * pi), kSumGate);
  }
  gt::CheckLE(tag + ": sum of volumes = solid angle (r_max^3 - r_min^3)/3",
              gt::RelErr(volume.Value(), solid_angle * shell.d3 / 3.0L), kSumGate, metric);
  gt::CheckLE(tag + ": sum of meridian areas = (r_max^2 - r_min^2) dtheta/2",
              gt::RelErr(meridian.Value(), 0.5L * shell.d2 * sector.width), kSumGate, metric);
  gt::CheckLE(tag + ": sum of r moments", gt::RelErr(int_r.Value(), solid_angle * shell.d4 / 4.0L),
              kSumGate, metric);
  gt::CheckLE(tag + ": sum of theta moments",
              gt::RelErr(int_theta.Value(), 2.0L * pi * sector.theta_sin * shell.d3 / 3.0L),
              kSumGate, metric);
  gt::CheckLE(tag + ": sum of R moments",
              gt::RelErr(int_R.Value(), 2.0L * pi * sector.sin2 * shell.d4 / 4.0L), kSumGate, metric);
  gt::CheckLE(tag + ": sum of R^2 moments",
              gt::RelErr(int_R2.Value(), 2.0L * pi * sector.sin3 * shell.d5 / 5.0L), kSumGate,
              metric);
  gt::CheckLE(tag + ": sum of r^3/3 moments",
              gt::RelErr(int_r3.Value(), solid_angle * shell.d6 / 18.0L), kSumGate, metric);
  gt::CheckLE(tag + ": sum of 1/r moments",
              gt::RelErr(int_inv_r.Value(), solid_angle * shell.d2 / 2.0L), kSumGate, metric);
  // Signed moments: error relative to the integral of the absolute integrand
  // over the sector (the sum itself may vanish, e.g. over a full shell).
  const char* signed_metric = "sums of signed moments over tilings, error / integral of |integrand|";
  gt::CheckLE(tag + ": sum of z moments",
              std::fabs(int_z.Value() - 2.0L * pi * sector.sin_cos * shell.d4 / 4.0L) /
                  (2.0L * pi * sector.sin_abs_cos * shell.d4 / 4.0L),
              kSumGate, signed_metric);
  gt::CheckLE(tag + ": sum of -cos(theta) moments",
              std::fabs(int_mcos.Value() + 2.0L * pi * sector.sin_cos * shell.d3 / 3.0L) /
                  (2.0L * pi * sector.sin_abs_cos * shell.d3 / 3.0L),
              kSumGate, signed_metric);
  gt::CheckLE(tag + ": sum of cot(theta)/r moments",
              std::fabs(int_cot.Value() - 2.0L * pi * sector.cos1 * shell.d2 / 2.0L) /
                  (2.0L * pi * sector.abs_cos * shell.d2 / 2.0L),
              kSumGate, signed_metric);

  // Radial faces: at every radius the areas add up to solid_angle * r^2, and
  // the lever-arm moments to 2 pi r^3 * integral of sin^2.
  long double worst_area = 0.0L, worst_lever = 0.0L;
  for (std::size_t i = 0; i < r.size(); ++i) {
    Sum area, lever;
    for (std::size_t j = 0; j + 1 < t.size(); ++j) {
      const ref::FaceMeasures f = ref::ComputeRadialFaceMeasures({r[i], t[j], t[j + 1]});
      area.Add(f.area.value);
      lever.Add(f.integral_R.value);
    }
    const long double ri = r[i];
    worst_area = std::fmax(worst_area, gt::RelErr(area.Value(), solid_angle * ri * ri));
    worst_lever =
        std::fmax(worst_lever, gt::RelErr(lever.Value(), 2.0L * pi * sector.sin2 * ri * ri * ri));
  }
  gt::CheckLE(tag + ": radial face areas at every radius add up to solid angle * r^2", worst_area,
              kSumGate, "sums of radial face areas vs solid angle * r^2, rel err");
  gt::CheckLE(tag + ": radial face lever-arm moments at every radius", worst_lever, kSumGate,
              "sums of radial face areas vs solid angle * r^2, rel err");

  // Angular faces: at every interior colatitude the areas of the radial
  // pieces add up to the area of the whole conical face.
  long double worst_cone = 0.0L;
  bool axis_zero = true;
  for (std::size_t j = 0; j < t.size(); ++j) {
    Sum area;
    for (std::size_t i = 0; i + 1 < r.size(); ++i) {
      area.Add(ref::ComputeAngularFaceMeasures({t[j], r[i], r[i + 1]}).area.value);
    }
    if (ref::IsOnAxis(t[j])) {
      axis_zero = axis_zero && area.Value() == 0.0L;
    } else {
      const gt::ClosedFace whole = gt::ClosedAngularFace({t[j], r.front(), r.back()});
      worst_cone = std::fmax(worst_cone, gt::RelErr(area.Value(), whole.area));
    }
  }
  gt::CheckLE(tag + ": angular face areas at every colatitude add up to the whole cone", worst_cone,
              kSumGate, "sums of angular face areas vs whole cone, rel err");
  if (full_shell) gt::Check(axis_zero, tag + ": angular faces on both poles sum to exactly 0.0");
}

}  // namespace

int main() {
  const double m_pi = static_cast<double>(ref::kSouthPoleColatitude);  // binary64 M_PI

  // Full shells, both polar caps.
  CheckTiling("full shell 1..2 m, uniform r, uniform theta", UniformFaces(1.0, 2.0, 64),
              UniformFaces(0.0, m_pi, 128));
  CheckTiling("full shell 1.7e9..3.5e10 m, geometric r, uniform theta",
              GeometricFaces(1.7e9, 3.5e10, 256), UniformFaces(0.0, m_pi, 64));
  CheckTiling("full shell 1.7e9..3.5e10 m, geometric r (1024), uniform theta",
              GeometricFaces(1.7e9, 3.5e10, 1024), UniformFaces(0.0, m_pi, 16));
  CheckTiling("full shell 1..2 m, geometric r, odd number of theta cells",
              GeometricFaces(1.0, 2.0, 7), UniformFaces(0.0, m_pi, 5));
  CheckTiling("full shell as a single cell", UniformFaces(0.5, 40.0, 1), UniformFaces(0.0, m_pi, 1));

  // Hemispheres (the equatorial bound is the binary64 M_PI/2, 6.1e-17 rad
  // short of pi/2; the analytic values use that actual bound).
  CheckTiling("northern hemisphere 1..2 m", UniformFaces(1.0, 2.0, 16),
              UniformFaces(0.0, m_pi / 2.0, 32));
  CheckTiling("southern hemisphere 1.7e9..3.5e10 m, geometric r",
              GeometricFaces(1.7e9, 3.5e10, 32), UniformFaces(m_pi / 2.0, m_pi, 32));

  // Partial sectors without an axis.
  CheckTiling("sector theta in [0.3, 2.1] rad, 1..2 m", UniformFaces(1.0, 2.0, 16),
              UniformFaces(0.3, 2.1, 24));
  CheckTiling("thin equatorial sector theta in [pi/2 - 1e-3, pi/2 + 1e-3], geometric r",
              GeometricFaces(1.7e9, 3.5e10, 32), UniformFaces(m_pi / 2.0 - 1.0e-3, m_pi / 2.0 + 1.0e-3, 8));
  CheckTiling("sector next to the south pole theta in [3.0, 3.14159] rad",
              UniformFaces(1.0, 2.0, 8), UniformFaces(3.0, 3.14159, 16));

  return gt::Finish("geometry.ring_sums");
}
