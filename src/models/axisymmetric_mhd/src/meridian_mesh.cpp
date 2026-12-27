// src/meridian_mesh.cpp -- exact measures of the spherical-meridian mesh.
// See include/amps_mhd/meridian_mesh.hpp for the conventions.
//
// Every table is a closed form of the face coordinates.  The forms below are
// chosen so that no term is the difference of two nearly equal numbers:
//
// Radial (r_- < r_+, h = r_+ - r_-):
//   D(r^2) = h (r_+ + r_-)
//   D(r^3) = h (r_+^2 + r_+ r_- + r_-^2)
//   D(r^4) = h (r_+ + r_-) (r_+^2 + r_-^2)
//   D(r^5) = h (r_+^4 + r_+^3 r_- + r_+^2 r_-^2 + r_+ r_-^3 + r_-^4)
// so that ratios such as D(r^4)/D(r^3) need no subtraction at all.
//
// Angular (theta_- < theta_+, S = theta_+ + theta_-, d = theta_+ - theta_-):
//   I1 = integral of sin        = cos theta_- - cos theta_+ = 2 sin(S/2) sin(d/2)
//   Ic = integral of cos        = sin theta_+ - sin theta_- = 2 cos(S/2) sin(d/2)
//   I2 = integral of sin^2      = [ (d - sin d) + 2 sin d sin^2(S/2) ] / 2
//   I3 = integral of sin^3      = I1 [ sin^2 theta_- + sin^2 theta_+
//                                      + sin^2(d/2) + sin^2(S/2) ] / 3
//   integral of sin cos         = (1/2) sin S sin d
// Derivations:
//   I2: integral of sin^2 = d/2 - (sin 2 theta_+ - sin 2 theta_-)/4 and
//       sin 2 theta_+ - sin 2 theta_- = 2 cos S sin d, hence
//       I2 = [d - sin d cos S]/2 = [(d - sin d) + sin d (1 - cos S)]/2.
//   I3: integral of sin^3 = (c_- - c_+) - (c_-^3 - c_+^3)/3 with c = cos, i.e.
//       I1 [1 - (c_-^2 + c_- c_+ + c_+^2)/3]; the bracket equals
//       [(1 - c_-^2) + (1 - c_+^2) + (1 - c_- c_+)]/3 and
//       1 - c_- c_+ = sin^2(d/2) + sin^2(S/2).
// The only remaining cancellations are d - sin d and sin d - d cos d, which
// are evaluated by their Taylor series for small d (XMinusSin, SinMinusXCos).
//
// Volume centroid in theta (weight sin theta), with m = S/2 and h = d/2:
//   <theta> = m + cos(m) [sin h - h cos h] / [sin(m) sin(h)]
//           = m + 2 cos(m) [sin h - h cos h] / I1,
// from  integral of (theta - m) sin(theta) = 2 cos(m) (sin h - h cos h).
// For a polar cap [0, d] this gives 2d/3 to leading order.
//
// Cell mean of B_theta from the two conical-face fluxes.  The moment
// H = sin(theta) B_theta is known on the faces, H_f = F_f / (pi D(r^2)).  For a
// field that is regular on the axis H is proportional to sin^2(theta) there,
// i.e. linear in eta = -cos(theta); H is therefore interpolated linearly in
// eta.  The volume mean of B_theta is  integral of H d(theta) / I1, and with
//   J-  = integral of (cos theta_- - cos theta) d(theta)
//       =  cos(theta_-) (d - sin d) + 2 sin(theta_-) sin^2(d/2),
//   J+  = integral of (cos theta - cos theta_+) d(theta)
//       = -cos(theta_+) (d - sin d) + 2 sin(theta_+) sin^2(d/2),   J- + J+ = I1 d,
// it equals  (H_- J+ + H_+ J-) / I1^2.  The weights J+/I1^2 and J-/I1^2 are
// exchanged by the reflection theta -> pi - theta, as they must be.
//
// Cells of the southern half (theta_- >= pi/2).  A face coordinate is a
// binary64 number and stands for that real number, with one exception: the
// binary64 value nearest pi (kPi, which is 1.2246e-16 below pi) IS the south
// pole, i.e. exactly pi.  Next to the south pole sin(S/2) is small while S/2
// itself is close to pi, so forming S/2 from the two faces would lose the
// relative accuracy of a thin polar cell to the rounding of the sum.  For
// these cells the angles are therefore measured from the south pole,
//   a = pi - theta = (kPi - theta) + (pi - kPi),
// where the first difference is exact (both numbers lie within a factor of
// two of each other) and the second term is the next word of pi; then
//   sin(S/2) = sin((a_- + a_+)/2),   cos(S/2) = -cos((a_- + a_+)/2),
// and the width of the cell that ends ON the pole is d = a_- (its real width
// pi - theta_-, not kPi - theta_-).  Every other width is theta_+ - theta_-,
// which is exact.  The formulas above are then used unchanged.
#include "amps_mhd/meridian_mesh.hpp"

#include <cmath>
#include <string>
#include <utility>

namespace AMPS::MHD {

namespace {

// x - sin(x) without cancellation.
// For |x| < 0.3 the alternating series
//   x^3/6 (1 - x^2/20 (1 - x^2/42 (1 - x^2/72 (1 - x^2/110 (1 - x^2/156)))))
// is used; the first neglected term is 6 x^12 / 15! relative to the result,
// below 3e-18 at |x| = 0.3.  For larger |x| the direct difference loses at
// most log10(6 / x^2) < 2 decimal digits.
double XMinusSin(double x) {
  if (std::fabs(x) >= 0.3) return x - std::sin(x);
  const double x2 = x * x;
  return x * x2 / 6.0 *
         (1.0 - x2 / 20.0 * (1.0 - x2 / 42.0 * (1.0 - x2 / 72.0 * (1.0 - x2 / 110.0 * (1.0 - x2 / 156.0)))));
}

// sin(x) - x cos(x) without cancellation.  The series is
//   sum_{k>=1} (-1)^(k+1) 2k x^(2k+1) / (2k+1)!
//   = x^3/3 - x^5/30 + x^7/840 - x^9/45360 + x^11/3991680 - x^13/518918400 + ...
// For |x| < 0.3 seven terms are used; the first neglected term is below
// 2e-17 of the result.  For larger |x| the direct difference loses at most
// log10(3 / x^2) < 2 decimal digits.
double SinMinusXCos(double x) {
  if (std::fabs(x) >= 0.3) return std::sin(x) - x * std::cos(x);
  const double x2 = x * x;
  return x * x2 *
         (1.0 / 3.0 -
          x2 * (1.0 / 30.0 -
                x2 * (1.0 / 840.0 - x2 * (1.0 / 45360.0 - x2 * (1.0 / 3991680.0 - x2 * (1.0 / 518918400.0 - x2 / 93405312000.0))))));
}

// pi minus the binary64 number nearest pi (kPi): the next word of pi.
constexpr double kPiTail = 1.2246467991473532e-16;

Error Invalid(const std::string& detail, std::int64_t index = -1) {
  return MakeError(Code::invalid_input, "MeridianMesh", detail, index);
}

}  // namespace

Result<MeridianMesh> MeridianMesh::Create(const MeridianMeshSpec& s) {
  if (s.nr < 1 || s.ntheta < 1) return Invalid("nr and ntheta must be at least 1");
  if (s.nr > kMeridianMaxCellsPerDirection || s.ntheta > kMeridianMaxCellsPerDirection)
    return Invalid("more than " + std::to_string(kMeridianMaxCellsPerDirection) + " cells in one direction");
  if (!std::isfinite(s.r_min_m) || !std::isfinite(s.r_max_m) || !(s.r_min_m > 0.0) || !(s.r_max_m > s.r_min_m))
    return Invalid("radii must be finite with 0 < r_min < r_max");
  if (!std::isfinite(s.theta_min_rad) || !std::isfinite(s.theta_max_rad) || !(s.theta_min_rad >= 0.0) ||
      !(s.theta_max_rad <= kPi) || !(s.theta_max_rad > s.theta_min_rad))
    return Invalid("angles must be finite with 0 <= theta_min < theta_max <= pi");
  std::vector<double> r(static_cast<std::size_t>(s.nr) + 1), th(static_cast<std::size_t>(s.ntheta) + 1);
  const double log_ratio = std::log(s.r_max_m / s.r_min_m);
  for (int i = 0; i <= s.nr; ++i) {
    const double f = static_cast<double>(i) / s.nr;
    r[i] = s.spacing == RadialSpacing::uniform ? s.r_min_m + (s.r_max_m - s.r_min_m) * f
                                               : s.r_min_m * std::exp(log_ratio * f);
  }
  for (int j = 0; j <= s.ntheta; ++j)
    th[j] = s.theta_min_rad + (s.theta_max_rad - s.theta_min_rad) * (static_cast<double>(j) / s.ntheta);
  // The end faces are the given numbers exactly (an axis must stay an axis).
  r.front() = s.r_min_m;
  r.back() = s.r_max_m;
  th.front() = s.theta_min_rad;
  th.back() = s.theta_max_rad;
  return FromFaces(std::move(r), std::move(th));
}

namespace {
Status CheckFaceCounts(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() < 2 || b.size() < 2) return Invalid("at least two faces are needed in each direction");
  if (a.size() - 1 > static_cast<std::size_t>(kMeridianMaxCellsPerDirection) ||
      b.size() - 1 > static_cast<std::size_t>(kMeridianMaxCellsPerDirection))
    return Invalid("more than " + std::to_string(kMeridianMaxCellsPerDirection) + " cells in one direction");
  return Status::Ok();
}
}  // namespace

Result<MeridianMesh> MeridianMesh::FromFaces(std::vector<double> r_face_m, std::vector<double> theta_face_rad) {
  const Status counts = CheckFaceCounts(r_face_m, theta_face_rad);
  if (!counts.ok()) return counts.error();
  MeridianMesh m;
  m.geometry_ = MeridianGeometry::spherical;
  m.nr_ = static_cast<int>(r_face_m.size()) - 1;
  m.ntheta_ = static_cast<int>(theta_face_rad.size()) - 1;
  m.r_ = std::move(r_face_m);
  m.theta_ = std::move(theta_face_rad);
  const Status st = m.Build();
  if (!st.ok()) return st.error();
  return m;
}

Result<MeridianMesh> MeridianMesh::CartesianFromFaces(std::vector<double> x_face_m, std::vector<double> y_face_m) {
  const Status counts = CheckFaceCounts(x_face_m, y_face_m);
  if (!counts.ok()) return counts.error();
  MeridianMesh m;
  m.geometry_ = MeridianGeometry::cartesian;
  m.nr_ = static_cast<int>(x_face_m.size()) - 1;
  m.ntheta_ = static_cast<int>(y_face_m.size()) - 1;
  m.r_ = std::move(x_face_m);
  m.theta_ = std::move(y_face_m);
  const Status st = m.Build();
  if (!st.ok()) return st.error();
  return m;
}

Result<MeridianMesh> MeridianMesh::CreateCartesian(double x_min_m, double x_max_m, int nx, double y_min_m,
                                                   double y_max_m, int ny) {
  if (nx < 1 || ny < 1) return Invalid("nx and ny must be at least 1");
  if (nx > kMeridianMaxCellsPerDirection || ny > kMeridianMaxCellsPerDirection)
    return Invalid("more than " + std::to_string(kMeridianMaxCellsPerDirection) + " cells in one direction");
  if (!std::isfinite(x_min_m) || !std::isfinite(x_max_m) || !std::isfinite(y_min_m) || !std::isfinite(y_max_m) ||
      !(x_max_m > x_min_m) || !(y_max_m > y_min_m))
    return Invalid("slab limits must be finite with x_min < x_max and y_min < y_max");
  std::vector<double> x(static_cast<std::size_t>(nx) + 1), y(static_cast<std::size_t>(ny) + 1);
  for (int i = 0; i <= nx; ++i) x[i] = x_min_m + (x_max_m - x_min_m) * (static_cast<double>(i) / nx);
  for (int j = 0; j <= ny; ++j) y[j] = y_min_m + (y_max_m - y_min_m) * (static_cast<double>(j) / ny);
  x.front() = x_min_m;
  x.back() = x_max_m;
  y.front() = y_min_m;
  y.back() = y_max_m;
  return CartesianFromFaces(std::move(x), std::move(y));
}

Status MeridianMesh::Build() {
  const bool sph = spherical();
  const double two_pi = 2.0 * kPi;
  // ---- validation ------------------------------------------------------------
  for (int i = 0; i <= nr_; ++i) {
    if (!std::isfinite(r_[i])) return Invalid("non-finite radial face", i);
    if (i == 0 ? (sph && !(r_[0] > 0.0)) : !(r_[i] > r_[i - 1]))
      return Invalid(sph ? "radial faces must be positive and strictly increasing" : "x faces must be strictly increasing", i);
  }
  for (int j = 0; j <= ntheta_; ++j) {
    if (!std::isfinite(theta_[j])) return Invalid("non-finite angular face", j);
    if (sph && (!(theta_[j] >= 0.0) || !(theta_[j] <= kPi))) return Invalid("angular faces must lie in [0, pi]", j);
    if (j > 0 && !(theta_[j] > theta_[j - 1])) return Invalid("angular faces must be strictly increasing", j);
  }

  // ---- angular faces ---------------------------------------------------------
  sin_.assign(ntheta_ + 1, 1.0);  // the slab: every "sine" is 1, no axis
  cos_.assign(ntheta_ + 1, 0.0);
  axis_.assign(ntheta_ + 1, 0);
  if (sph) {
    for (int j = 0; j <= ntheta_; ++j) {
      if (theta_[j] == 0.0) {
        axis_[j] = 1;
        sin_[j] = 0.0;
        cos_[j] = 1.0;
      } else if (theta_[j] == kPi) {
        axis_[j] = 1;
        sin_[j] = 0.0;
        cos_[j] = -1.0;
      } else {
        sin_[j] = std::sin(theta_[j]);
        cos_[j] = std::cos(theta_[j]);
      }
    }
  }

  // ---- radial tables ---------------------------------------------------------
  ar_r_.resize(nr_ + 1);
  el_r_.resize(nr_ + 1);
  mer_r_.resize(nr_ + 1);
  lev_f_.resize(nr_ + 1);
  for (int i = 0; i <= nr_; ++i) {
    ar_r_[i] = sph ? two_pi * r_[i] * r_[i] : 1.0;  // radial-face area factor
    el_r_[i] = sph ? two_pi * r_[i] : 1.0;          // ring-length factor
    mer_r_[i] = sph ? r_[i] : 1.0;                  // meridian arc factor
    lev_f_[i] = sph ? r_[i] : 1.0;                  // lever-arm factor of a radial face
  }
  for (std::vector<double>* v : {&vol_r_, &at_r_, &sec_r_, &lsec_r_, &src_r_, &dr_, &xi_, &dr2_, &rbar_, &rface_bar_,
                                 &lev_r_, &lev2_r_, &lev_c_, &lev_rms_c_, &lev_line_c_})
    v->resize(nr_);
  for (int i = 0; i < nr_; ++i) {
    const double a = r_[i], b = r_[i + 1], h = b - a;
    dr_[i] = h;
    if (!sph) {
      vol_r_[i] = at_r_[i] = sec_r_[i] = lsec_r_[i] = xi_[i] = h;
      dr2_[i] = 2.0 * h;
      src_r_[i] = 0.0;
      rbar_[i] = rface_bar_[i] = 0.5 * (a + b);
      lev_r_[i] = lev2_r_[i] = lev_c_[i] = lev_rms_c_[i] = lev_line_c_[i] = 1.0;
      continue;
    }
    const double p2 = b + a;                                           // D(r^2)/h
    const double p3 = b * b + b * a + a * a;                           // D(r^3)/h
    const double p4 = (b + a) * (b * b + a * a);                       // D(r^4)/h
    const double p5 = b * b * b * b + b * b * b * a + b * b * a * a + b * a * a * a + a * a * a * a;  // D(r^5)/h
    xi_[i] = h * p3 / 3.0;                  // D(r^3)/3
    dr2_[i] = h * p2;                       // D(r^2)
    vol_r_[i] = two_pi * xi_[i];            // volume factor
    at_r_[i] = kPi * dr2_[i];               // conical-face area factor
    sec_r_[i] = 0.5 * dr2_[i];              // meridian-section factor
    lsec_r_[i] = xi_[i];                    // int R dA_phi = xi * eta
    src_r_[i] = kPi * dr2_[i];              // geometric-source factor
    rbar_[i] = 0.75 * p4 / p3;              // <r>   = (3/4) D(r^4)/D(r^3)
    rface_bar_[i] = 2.0 * p3 / (3.0 * p2);  // conical face <r> = (2/3) D(r^3)/D(r^2)
    lev_r_[i] = rbar_[i];
    lev2_r_[i] = 0.6 * p5 / p3;             // <r^2> = (3/5) D(r^5)/D(r^3)
    lev_c_[i] = rface_bar_[i];
    // Conical face, further moments of r (DECISIONS.md item 27):
    //   area weight r dr:  <r^2> = (1/2) D(r^4)/D(r^2) = (a^2 + b^2)/2;
    //   line weight dr:    <r>   = (a + b)/2.
    lev_rms_c_[i] = std::sqrt(0.5 * (a * a + b * b));
    lev_line_c_[i] = 0.5 * (a + b);
  }

  // ---- angular tables --------------------------------------------------------
  for (std::vector<double>* v : {&vol_t_, &dth_, &dsin_, &cbar_, &sbar_, &s2bar_, &tbar_, &bt_wm_, &bt_wp_, &srms_, &sline_})
    v->resize(ntheta_);
  for (int j = 0; j < ntheta_; ++j) {
    const double tm = theta_[j], tp = theta_[j + 1];
    double d = tp - tm;  // exact whenever the faces lie within a factor of two of each other
    if (!sph) {
      dth_[j] = d;
      vol_t_[j] = d;
      dsin_[j] = 0.0;
      cbar_[j] = 0.0;
      sbar_[j] = s2bar_[j] = srms_[j] = sline_[j] = 1.0;
      tbar_[j] = 0.5 * (tm + tp);
      bt_wm_[j] = bt_wp_[j] = 0.5;
      continue;
    }
    const double half_sum = 0.5 * (tp + tm);
    double sh, ch;  // sin(S/2), cos(S/2)
    if (tm >= 0.5 * kPi) {
      // Southern cell: angles measured from the south pole (header comment).
      const double am = (kPi - tm) + kPiTail;                         // pi - theta_-
      const double ap = axis_[j + 1] ? 0.0 : (kPi - tp) + kPiTail;    // pi - theta_+; exactly 0 on the pole
      if (axis_[j + 1]) d = am;                                       // the real width of a cell ending on the pole
      const double hs = 0.5 * (am + ap);                              // pi - S/2
      sh = std::sin(hs);
      ch = -std::cos(hs);
    } else {
      sh = std::sin(half_sum);
      ch = std::cos(half_sum);
    }
    dth_[j] = d;
    const double half_diff = 0.5 * d, sd2 = std::sin(half_diff);
    const double i1 = 2.0 * sh * sd2;                                   // integral of sin
    const double ic = 2.0 * ch * sd2;                                   // integral of cos
    const double i2 = 0.5 * (XMinusSin(d) + 2.0 * std::sin(d) * sh * sh);  // integral of sin^2
    vol_t_[j] = i1;
    dsin_[j] = ic;
    cbar_[j] = ch * std::cos(half_diff);   // <cos> = (1/2) sin S sin d / I1 = cos(S/2) cos(d/2)
    sbar_[j] = i2 / i1;                    // <sin>   = I2/I1
    s2bar_[j] = (sin_[j] * sin_[j] + sin_[j + 1] * sin_[j + 1] + sd2 * sd2 + sh * sh) / 3.0;  // <sin^2> = I3/I1
    // Radial face, further moments of sin (DECISIONS.md item 27): the area
    // weight of a radial face is the cell's, sin d(theta), so its second
    // moment is <sin^2> above; the meridian trace has the weight d(theta).
    srms_[j] = std::sqrt(s2bar_[j]);
    sline_[j] = i1 / d;                    // <sin> along the arc = I1 / (theta_+ - theta_-)
    tbar_[j] = half_sum + 2.0 * ch * SinMinusXCos(half_diff) / i1;      // <theta>
    const double xms = XMinusSin(d), s2 = 2.0 * sd2 * sd2;
    const double j_minus = cos_[j] * xms + sin_[j] * s2;                // J-
    const double j_plus = -cos_[j + 1] * xms + sin_[j + 1] * s2;        // J+
    bt_wm_[j] = j_plus / (i1 * i1);
    bt_wp_[j] = j_minus / (i1 * i1);
  }
  return Status::Ok();
}

}  // namespace AMPS::MHD
