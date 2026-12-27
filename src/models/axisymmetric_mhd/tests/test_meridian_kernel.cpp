// tests/test_meridian_kernel.cpp -- kernel tests of the meridian mesh and of
// the staggered magnetic fluxes (part 2, stage A; rows mesh.* and induction.*
// of tests/expected/meridian.txt; gates of DECISIONS.md item 21).
//
// Nothing here advances the two-dimensional solver: the tests exercise the
// production mesh tables (src/meridian_mesh.cpp) and the production flux
// container and Faraday update (src/meridian_induction.cpp) directly.
//
// Oracles (independent of the code under test)
// ---------------------------------------------
//   * reference/geometry: every ring measure and moment by extended-precision
//     QUADRATURE of the defining integral (no antiderivative), and the flux
//     of an analytic field through a face by quadrature of B.n;
//   * closed forms written here in long double for the two sums (shell
//     volume, solid angle);
//   * Stokes' theorem with the orientation obtained here from the cross
//     product (normal) x (outward in-surface direction), not from the signs
//     of the production update;
//   * integer arithmetic for the divergence of a discrete curl.
//
// Conventions
// -----------
// SI units.  Spherical coordinates (r, theta, phi), right-handed.  A face
// coordinate is a binary64 number and stands for that real number, except
// that the binary64 number nearest pi denotes the south pole itself (the
// mesh and the oracle share this convention; it is the only way to state
// "the last face lies on the axis").
//
// The meshes are fixed below, before any run:
//   unit_shell     r 1..2 m, full shell, 24 x 48, uniform
//   heliosphere    r 2.5 solar radii .. 1 au, full shell, 96 x 64, logarithmic
//   hemisphere     r 1..2 m, theta 0..pi/2, 16 x 16, uniform
//   sector         r 0.5..40 m, theta 0.3..1.2, 20 x 12, logarithmic (no axis)
//   graded         explicit faces with cells as thin as 1e-9 (relative) in r
//                  and 1e-7 rad next to BOTH poles
//   cap_1024x256   r 2.5 solar radii .. 1 au, theta 0..pi/4, logarithmic
//   ring_512x1024  r 1..2 m, full shell, uniform (the magnetic-ring mesh)
// "Resolved positive measures" (item 21) are all measures of these meshes
// that do not lie on the axis.  On the two large meshes the oracle is
// evaluated on five rows and three columns; every measure is the product of
// one radial and one angular table entry, so these cells exercise every
// entry of every table.
//
// Readings recorded for the owner's review (DECISIONS.md item 21):
//   * "the mirrored mesh gives identical measures" cannot hold bit for bit,
//     because pi - theta is not a binary64 number: the mirrored faces are
//     the rounded values and the measures are compared within the geometry
//     gate 1e-12, on meshes whose angular cells are at least 1e-3 rad wide
//     (rounding a face by 2.2e-16 rad changes a cell of that width by less
//     than 1e-12 of itself);
//   * face fluxes set from corner values of Psi are compared with the
//     quadrature of B.n within 1e-12 of the largest unsigned face flux of
//     the mesh (a corner value of Psi carries the flux of the whole cap, so
//     its rounding is not small against the flux of one small face);
//   * "to round-off" for the Stokes update is 1e-15 of the summed absolute
//     operands of the update.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "amps_mhd/meridian_induction.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/result_row.hpp"
#include "amps_mhd_reference/error.hpp"
#include "amps_mhd_reference/ring_fields.hpp"
#include "amps_mhd_reference/ring_integrals.hpp"
#include "amps_mhd_reference/ring_measures.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
namespace Ref = AMPS::MHD::Reference;
using Clock = std::chrono::steady_clock;

namespace {

// Gates of DECISIONS.md item 21 (proposed; not approved).
constexpr double kGeometryGate = 1e-12;       // relative error of measures, centroids, moments, identities
constexpr double kInitialImbalanceGate = 1e-13;   // initial flux imbalance / face scale
constexpr double kFaceFluxGate = 1e-12;       // face flux against quadrature / largest unsigned face flux
constexpr double kDriftGate = 1e-12;          // drift of the flux imbalance / local scale
constexpr double kInstantGate = 1e-10;        // instantaneous imbalance / largest sum of unsigned fluxes
constexpr double kRoundoffGate = 1e-15;       // Stokes update / summed absolute operands
// The oracle's own error estimate must stay below one tenth of the gate it
// judges; otherwise the row is SKIP (reference not available to the accuracy).
constexpr double kOracleAllowance = 1e-13;

const long double kPiL = Ref::kPi;
const double kSolarRadius_m = 6.957e8;        // nominal solar radius (IAU 2015 B3)
const double kAu_m = 1.495978707e11;          // astronomical unit (IAU 2012 B2)

// ---------------------------------------------------------------------------
// Row bookkeeping
// ---------------------------------------------------------------------------
struct Worst {
  double value = 0.0;
  std::string where;
  long count = 0;
  void Add(double v, const std::function<std::string()>& where_fn) {
    ++count;
    if (!(v <= value)) {  // also catches NaN
      value = v;
      where = where_fn();
    }
  }
};

struct Checker {
  RunContext* ctx;
  int not_pass = 0;
  void Row(const std::string& name, double measured, double threshold, const std::string& comparison,
           const std::string& unit, const std::string& oracle, const std::string& reason, const std::string& where,
           double elapsed, std::vector<std::pair<std::string, double>> extra = {}, bool pass_extra = true,
           const std::string& skip_reason = "") {
    ResultRow r;
    r.name = name;
    r.measured = measured;
    r.unit = unit;
    r.threshold = threshold;
    r.comparison = comparison;
    r.oracle = oracle;
    r.max_location = where;
    r.elapsed_s = elapsed;
    r.extra = std::move(extra);
    bool met = false;
    if (comparison == "<=") met = measured <= threshold;
    else if (comparison == "==") met = measured == threshold;
    if (!skip_reason.empty()) {
      r.status = "SKIP";
      r.reason = skip_reason;
    } else {
      r.status = (met && pass_extra) ? "PASS" : "FAIL";
      r.reason = reason;
    }
    if (r.status != "PASS") ++not_pass;
    const Status st = Emit(*ctx, r);
    if (!st.ok()) {
      std::cerr << st.error().Describe() << '\n';
      ++not_pass;
    }
  }
};

double Rel(double got, long double exact) {
  return static_cast<double>(std::fabs((static_cast<long double>(got) - exact) / exact));
}
// Error against `exact`, in units of a positive scale (for signed quantities
// that may vanish).
double Scaled(double got, long double exact, long double scale) {
  return static_cast<double>(std::fabs((static_cast<long double>(got) - exact) / scale));
}

std::string At(const std::string& mesh, const char* what, int i, int j) {
  return mesh + " " + what + " (" + std::to_string(i) + "," + std::to_string(j) + ")";
}

// ---------------------------------------------------------------------------
// The meshes
// ---------------------------------------------------------------------------
struct NamedMesh {
  std::string name;
  MeridianMesh mesh;
  bool sampled;   // oracle on selected rows and columns only
  bool mirror;    // used by the mirror row (angular cells >= 1e-3 rad)
};

MeridianMesh MustCreate(const MeridianMeshSpec& s) {
  auto m = MeridianMesh::Create(s);
  if (!m.ok()) throw std::runtime_error("mesh: " + m.error().Describe());
  return std::move(m.value());
}

std::vector<NamedMesh> Meshes() {
  std::vector<NamedMesh> out;
  out.push_back({"unit_shell", MustCreate({1.0, 2.0, 0.0, kPi, 24, 48, RadialSpacing::uniform}), false, true});
  out.push_back({"heliosphere",
                 MustCreate({2.5 * kSolarRadius_m, kAu_m, 0.0, kPi, 96, 64, RadialSpacing::logarithmic}), false, true});
  out.push_back({"hemisphere", MustCreate({1.0, 2.0, 0.0, 0.5 * kPi, 16, 16, RadialSpacing::uniform}), false, true});
  out.push_back({"sector", MustCreate({0.5, 40.0, 0.3, 1.2, 20, 12, RadialSpacing::logarithmic}), false, true});
  {
    std::vector<double> r = {1.0, 1.0 + 1e-9, 1.001, 1.5, 4.0, 4.0000001, 30.0};
    std::vector<double> th = {0.0,        1e-7,       1e-4,       0.01,       0.4, 1.5, 0.5 * kPi, 1.6,
                              2.9,        kPi - 0.02, kPi - 1e-4, kPi - 1e-7, kPi};
    auto m = MeridianMesh::FromFaces(r, th);
    if (!m.ok()) throw std::runtime_error("graded mesh: " + m.error().Describe());
    out.push_back({"graded", std::move(m.value()), false, false});
  }
  out.push_back({"cap_1024x256",
                 MustCreate({2.5 * kSolarRadius_m, kAu_m, 0.0, 0.25 * kPi, 1024, 256, RadialSpacing::logarithmic}), true,
                 false});
  out.push_back({"ring_512x1024", MustCreate({1.0, 2.0, 0.0, kPi, 512, 1024, RadialSpacing::uniform}), true, true});
  return out;
}

// Indices at which the oracle is evaluated in one direction.
std::vector<int> Selected(int n, bool sampled, bool few) {
  std::vector<int> v;
  if (!sampled) {
    for (int k = 0; k < n; ++k) v.push_back(k);
    return v;
  }
  if (few) v = {0, n / 2, n - 1};
  else v = {0, 1, n / 2, n - 2, n - 1};
  std::sort(v.begin(), v.end());
  v.erase(std::unique(v.begin(), v.end()), v.end());
  v.erase(std::remove_if(v.begin(), v.end(), [n](int k) { return k < 0 || k >= n; }), v.end());
  return v;
}

// (i, j) pairs: every i on selected j, and every j on selected i.
template <class F>
void ForSelected(int ni, int nj, bool sampled, F&& f) {
  if (!sampled) {
    for (int i = 0; i < ni; ++i)
      for (int j = 0; j < nj; ++j) f(i, j);
    return;
  }
  const std::vector<int> js = Selected(nj, true, false), is = Selected(ni, true, true);
  for (int i = 0; i < ni; ++i)
    for (int j : js) f(i, j);
  for (int i : is)
    for (int j = 0; j < nj; ++j)
      if (!std::binary_search(js.begin(), js.end(), j)) f(i, j);
}

// Colatitude of a face as the real number it stands for (long double).
long double RealTheta(double theta) { return theta == kPi ? kPiL : static_cast<long double>(theta); }

// pi - theta as a real number (two-word pi of the oracle); exactly 0 on the
// south pole.  Used wherever an angle is measured next to that pole: kPiL
// itself is 5e-20 away from pi, which is not small against a cell 1e-7 wide.
long double Supplement(double theta) { return Ref::ColatitudeSupplement(static_cast<long double>(theta)); }

bool Southern(double theta_minus) { return theta_minus >= 0.5 * kPi; }

// Width theta_+ - theta_- of an angular cell as a real number.
long double Width(double tm, double tp) {
  return Southern(tm) ? Supplement(tm) - Supplement(tp) : RealTheta(tp) - RealTheta(tm);
}

// integral of sin between two colatitudes, 2 sin(S/2) sin(d/2), in long double.
long double SineIntegral(double tm, double tp) {
  if (Southern(tm)) return 2.0L * std::sin(0.5L * (Supplement(tm) + Supplement(tp))) * std::sin(0.5L * Width(tm, tp));
  return 2.0L * std::sin(0.5L * (RealTheta(tp) + RealTheta(tm))) * std::sin(0.5L * Width(tm, tp));
}

// ---------------------------------------------------------------------------
// mesh.*: measures against the quadrature oracle
// ---------------------------------------------------------------------------
struct OracleWatch {
  double worst = 0.0;  // largest relative error estimate of an oracle value used
  std::string what;    // which value that was
  void Note(double v, const char* name) {
    if (!(v <= worst)) {
      worst = v;
      what = name;
    }
  }
  void Use(const Ref::Estimate& e, const char* name) {
    if (e.value != 0.0L) Note(static_cast<double>(std::fabs(e.abs_error / e.value)), name);
  }
  // An adaptive integral: its best estimate, with the reported error taken
  // relative to the integral of |f| (the natural scale of a signed integral).
  long double Use(const Ref::QuadratureResult& q, const char* name) {
    if (!std::isfinite(static_cast<double>(q.estimate)) || !(q.l1 >= 0.0L))
      throw std::runtime_error(std::string("oracle integral not finite: ") + name + " (" + Ref::ToString(q.status) + ")");
    if (q.l1 > 0.0L) Note(static_cast<double>(q.abs_error / q.l1), name);
    return q.estimate;
  }
};

// Control of the oracle's adaptive integrals over one cell: accuracy relative
// to the integral of |f|; four initial panels per direction (the integrands
// vary on the scale of the cell).
Ref::QuadratureControl CellControl() {
  Ref::QuadratureControl k;
  k.rel_tol = 0.0L;
  k.rel_tol_l1 = 1e-15L;
  k.initial_panels = 4;
  return k;
}

void MeasuresAgainstOracle(Checker& ck, const std::vector<NamedMesh>& meshes) {
  const auto t0 = Clock::now();
  Worst volume, area_r, area_theta, ring, area_phi, centroid, lever, pr, pt, field;
  // Error estimates of the oracle values used, kept per kind of value so that
  // each row is judged against the oracle values it actually uses.
  OracleWatch w_volume, w_area_r, w_area_theta, w_ring, w_section, w_centroid, w_lever, w_pr, w_pt, w_field;
  long axis_nonzero = 0, axis_seen = 0, axis_disagree = 0;
  for (const NamedMesh& nm : meshes) {
    const MeridianMesh& m = nm.mesh;
    const std::string& name = nm.name;
    const std::vector<double>& r = m.r_face_m();
    const std::vector<double>& th = m.theta_face_rad();
    const int nr = m.nr(), nt = m.ntheta();

    // ---- cells ---------------------------------------------------------------
    ForSelected(nr, nt, nm.sampled, [&](int i, int j) {
      const Ref::RingCell c{r[i], r[i + 1], th[j], th[j + 1]};
      const Ref::CellMeasures o = Ref::ComputeCellMeasures(c);
      w_volume.Use(o.volume, "cell volume");
      w_section.Use(o.meridian_area, "meridian section area");
      w_centroid.Use(o.mean_r, "cell <r>");
      w_centroid.Use(o.mean_theta, "cell <theta>");
      w_lever.Use(o.mean_R, "cell <R>");
      w_lever.Use(o.mean_R2, "cell <R^2>");
      w_pr.Use(o.integral_inv_r, "int 1/r dV");
      // The signed integrals: error estimate against the positive scale used below.
      w_lever.Note(static_cast<double>(o.mean_z.abs_error / o.mean_r.value), "cell <z>");
      volume.Add(Rel(m.volume_m3(i, j), o.volume.value), [&] { return At(name, "cell", i, j); });
      area_phi.Add(Rel(m.area_phi_m2(i, j), o.meridian_area.value), [&] { return At(name, "section", i, j); });
      // The two sides of the meridian section: the arc r_f D(theta) and D(r).
      const long double dtheta = Width(th[j], th[j + 1]);
      for (int side = 0; side < 2; ++side)
        area_phi.Add(Rel(m.meridian_length_r_m(i + side, j), static_cast<long double>(r[i + side]) * dtheta),
                     [&] { return At(name, "arc", i + side, j); });
      area_phi.Add(Rel(m.meridian_length_theta_m(i), static_cast<long double>(r[i + 1]) - r[i]),
                   [&] { return At(name, "segment", i, j); });
      // Centroids.
      centroid.Add(Rel(m.centroid_r_m(i), o.mean_r.value), [&] { return At(name, "<r>", i, j); });
      centroid.Add(Rel(m.centroid_theta_rad(j), o.mean_theta.value), [&] { return At(name, "<theta>", i, j); });
      // Lever-arm moments.  <z> may vanish: its error is measured in units of <r>.
      lever.Add(Rel(m.mean_lever_arm_m(i, j), o.mean_R.value), [&] { return At(name, "<R>", i, j); });
      lever.Add(Rel(m.mean_lever_arm2_m2(i, j), o.mean_R2.value), [&] { return At(name, "<R^2>", i, j); });
      lever.Add(Scaled(m.mean_axial_m(i, j), o.mean_z.value, o.mean_r.value), [&] { return At(name, "<z>", i, j); });
      const Ref::QuadratureResult sec = Ref::IntegrateMeridianSection(
          c, Ref::PointField([](const Ref::MeridianPoint& p) { return p.R; }), CellControl());
      lever.Add(Rel(m.lever_section_m3(i, j), w_lever.Use(sec, "int R dA_phi")),
                [&] { return At(name, "int R dA_phi", i, j); });
      // Geometric-source integrals against quadrature, and the constant-
      // pressure identities  2 int(1/r) dV = D(A_r),  int(cot/r) dV = D(A_theta).
      pr.Add(Rel(m.inv_r_integral_m2(i, j), o.integral_inv_r.value), [&] { return At(name, "int 1/r", i, j); });
      pr.Add(std::fabs(2.0 * m.inv_r_integral_m2(i, j) - (m.area_r_m2(i + 1, j) - m.area_r_m2(i, j))) /
                 m.area_r_m2(i + 1, j),
             [&] { return At(name, "p D(A_r)", i, j); });
      // The angular source integral is signed and vanishes for a cell that is
      // symmetric about the equator: its error is measured in units of the
      // larger of the cell's two conical face areas ("p times the face area").
      const double face_scale = std::max(m.area_theta_m2(i, j + 1), m.area_theta_m2(i, j));
      w_pt.Note(static_cast<double>(o.integral_cot_theta_over_r.abs_error / face_scale), "int cot/r dV");
      pt.Add(Scaled(m.cot_over_r_integral_m2(i, j), o.integral_cot_theta_over_r.value, face_scale),
             [&] { return At(name, "int cot/r", i, j); });
      pt.Add(std::fabs(m.cot_over_r_integral_m2(i, j) - (m.area_theta_m2(i, j + 1) - m.area_theta_m2(i, j))) / face_scale,
             [&] { return At(name, "p D(A_theta)", i, j); });

      // Cell means of the poloidal field from the face fluxes (A2 item 2).
      // B_r: r^2 B_r = G(r) linear in r, no dependence on theta.  One linear
      // function serves the whole mesh, G = g0 (1 - 1.7 r / r_mid) with r_mid
      // the geometric mean radius (it changes sign inside the mesh).  It is
      // evaluated directly from r: a function defined by its two face values
      // would need (r - r_minus)/(r_plus - r_minus), which cannot be formed
      // accurately inside a cell 1e-9 wide.
      {
        const long double rm = r[i], rp = r[i + 1];
        const long double r_mid = std::sqrt(static_cast<long double>(r.front()) * r.back());
        const auto G = [r_mid](long double rr) { return 0.7L * (1.0L - 1.7L * rr / r_mid) * r_mid * r_mid; };  // [T m^2]
        const Ref::FaceMeasures fm = Ref::ComputeRadialFaceMeasures({rm, th[j], th[j + 1]});
        const Ref::FaceMeasures fp = Ref::ComputeRadialFaceMeasures({rp, th[j], th[j + 1]});
        const double flux_m = static_cast<double>(fm.area.value * G(rm) / (rm * rm));
        const double flux_p = static_cast<double>(fp.area.value * G(rp) / (rp * rp));
        const Ref::QuadratureResult q = Ref::IntegrateCellVolume(
            c, Ref::ScalarField([&](long double rr, long double) { return G(rr) / (rr * rr); }), CellControl());
        const long double exact = w_field.Use(q, "cell mean of B_r") / o.volume.value;
        const long double scale = q.l1 / o.volume.value;
        field.Add(Scaled(m.cell_Br_T(i, j, flux_m, flux_p), exact, scale), [&] { return At(name, "<B_r>", i, j); });
      }
      // B_theta: H = sin(theta) B_theta linear in -cos(theta) between the
      // faces, no dependence on r.  H vanishes on an axis face.
      {
        const bool axis_m = m.axis_face(j), axis_p = m.axis_face(j + 1);
        const long double hm = axis_m ? 0.0L : 0.9L, hp = axis_p ? 0.0L : -0.6L;  // H on the two faces [T]
        const long double dr2 = (static_cast<long double>(r[i + 1]) - r[i]) * (static_cast<long double>(r[i + 1]) + r[i]);
        const double flux_m = static_cast<double>(hm * kPiL * dr2);  // F = H pi D(r^2)
        const double flux_p = static_cast<double>(hp * kPiL * dr2);
        // Differences of eta = -cos(theta) as products, so that they keep
        // their accuracy next to the poles:
        //   eta - eta_minus = 2 sin((theta + theta_-)/2) sin((theta - theta_-)/2),
        // with every angle of a southern cell measured from the south pole
        // (the point's `supplement` is accurate there, its `theta` is not).
        const bool south = Southern(th[j]);
        const long double tm = RealTheta(th[j]), tp = RealTheta(th[j + 1]);
        const long double am = south ? Supplement(th[j]) : 0.0L, ap = south ? Supplement(th[j + 1]) : 0.0L;
        const long double width = SineIntegral(th[j], th[j + 1]);
        const Ref::QuadratureResult q = Ref::IntegrateCellVolume(
            c, Ref::PointField([&](const Ref::MeridianPoint& p) -> long double {
              if (p.sin_theta == 0.0L) return 0.0L;  // on the axis H/sin -> 0 for a regular field
              long double from_m, from_p;
              if (south) {
                from_m = 2.0L * std::sin(0.5L * (am + p.supplement)) * std::sin(0.5L * (am - p.supplement));
                from_p = 2.0L * std::sin(0.5L * (p.supplement + ap)) * std::sin(0.5L * (p.supplement - ap));
              } else {
                from_m = 2.0L * std::sin(0.5L * (p.theta + tm)) * std::sin(0.5L * (p.theta - tm));
                from_p = 2.0L * std::sin(0.5L * (tp + p.theta)) * std::sin(0.5L * (tp - p.theta));
              }
              return (hm * from_p + hp * from_m) / width / p.sin_theta;
            }),
            CellControl());
        const long double exact = w_field.Use(q, "cell mean of B_theta") / o.volume.value;
        const long double scale = q.l1 / o.volume.value;
        if (scale > 0.0L)
          field.Add(Scaled(m.cell_Btheta_T(i, j, flux_m, flux_p), exact, scale),
                    [&] { return At(name, "<B_theta>", i, j); });
      }
    });

    // ---- radial faces ----------------------------------------------------------
    ForSelected(nr + 1, nt, nm.sampled, [&](int i, int j) {
      const Ref::FaceMeasures o = Ref::ComputeRadialFaceMeasures({r[i], th[j], th[j + 1]});
      w_area_r.Use(o.area, "radial face area");
      w_lever.Use(o.mean_R, "radial face <R>");
      w_centroid.Use(o.mean_theta, "radial face <theta>");
      area_r.Add(Rel(m.area_r_m2(i, j), o.area.value), [&] { return At(name, "radial face", i, j); });
      lever.Add(Rel(m.radial_face_lever_arm_m(i, j), o.mean_R.value), [&] { return At(name, "radial face <R>", i, j); });
      // Second moment and line mean of the lever arm (DECISIONS.md item 27):
      // sqrt(int R^2 dA / A) by the oracle's adaptive quadrature over the
      // face, and <R> along the meridian arc from the closed form
      // r int sin d(theta) / (theta_+ - theta_-) in long double.
      {
        const Ref::QuadratureResult r2 = Ref::IntegrateRadialFace(
            Ref::RadialFace{r[i], th[j], th[j + 1]}, Ref::PointField([](const Ref::MeridianPoint& p) { return p.R * p.R; }),
            CellControl());
        const long double rms = std::sqrt(w_lever.Use(r2, "radial face int R^2 dA") / o.area.value);
        lever.Add(Rel(m.radial_face_rms_lever_arm_m(i, j), rms), [&] { return At(name, "radial face sqrt<R^2>", i, j); });
        const long double line = static_cast<long double>(r[i]) * SineIntegral(th[j], th[j + 1]) / Width(th[j], th[j + 1]);
        lever.Add(Rel(m.radial_face_line_lever_arm_m(i, j), line), [&] { return At(name, "radial face line <R>", i, j); });
      }
      // The area centroid of a radial face in theta equals the cell's.
      centroid.Add(Rel(m.centroid_theta_rad(j), o.mean_theta.value),
                   [&] { return At(name, "radial face <theta>", i, j); });
    });

    // ---- conical faces ---------------------------------------------------------
    ForSelected(nr, nt + 1, nm.sampled, [&](int i, int j) {
      const Ref::FaceMeasures o = Ref::ComputeAngularFaceMeasures({th[j], r[i], r[i + 1]});
      w_centroid.Use(o.mean_r, "conical face <r>");
      centroid.Add(Rel(m.conical_face_centroid_r_m(i), o.mean_r.value),
                   [&] { return At(name, "conical face <r>", i, j); });
      if (o.collapsed != m.axis_face(j)) ++axis_disagree;
      if (m.axis_face(j)) {
        ++axis_seen;
        if (m.area_theta_m2(i, j) != 0.0 || m.conical_face_lever_arm_m(i, j) != 0.0 || m.sin_face(j) != 0.0 ||
            m.conical_face_rms_lever_arm_m(i, j) != 0.0 || m.conical_face_line_lever_arm_m(i, j) != 0.0 || o.area.value != 0.0L)
          ++axis_nonzero;
        return;
      }
      w_area_theta.Use(o.area, "conical face area");
      w_lever.Use(o.mean_R, "conical face <R>");
      area_theta.Add(Rel(m.area_theta_m2(i, j), o.area.value), [&] { return At(name, "conical face", i, j); });
      lever.Add(Rel(m.conical_face_lever_arm_m(i, j), o.mean_R.value),
                [&] { return At(name, "conical face <R>", i, j); });
      // Second moment and line mean (DECISIONS.md item 27): sqrt(int R^2 dA / A)
      // by the oracle's quadrature, and R at the midpoint of the radial
      // segment (R is linear in r on a cone, so the midpoint value is the
      // line mean) from the oracle's point evaluation.
      {
        const Ref::QuadratureResult r2 = Ref::IntegrateAngularFace(
            Ref::AngularFace{th[j], r[i], r[i + 1]}, Ref::PointField([](const Ref::MeridianPoint& p) { return p.R * p.R; }),
            CellControl());
        const long double rms = std::sqrt(w_lever.Use(r2, "conical face int R^2 dA") / o.area.value);
        lever.Add(Rel(m.conical_face_rms_lever_arm_m(i, j), rms), [&] { return At(name, "conical face sqrt<R^2>", i, j); });
        const long double line = Ref::MakeMeridianPoint(0.5L * (static_cast<long double>(r[i]) + r[i + 1]), th[j]).R;
        lever.Add(Rel(m.conical_face_line_lever_arm_m(i, j), line), [&] { return At(name, "conical face line <R>", i, j); });
      }
    });

    // ---- edge rings ------------------------------------------------------------
    ForSelected(nr + 1, nt + 1, nm.sampled, [&](int i, int j) {
      const Ref::Estimate o = Ref::RingLength(r[i], th[j]);
      if (m.axis_face(j)) {
        ++axis_seen;
        if (m.ring_length_m(i, j) != 0.0 || o.value != 0.0L) ++axis_nonzero;
        return;
      }
      w_ring.Use(o, "ring length");
      ring.Add(Rel(m.ring_length_m(i, j), o.value), [&] { return At(name, "ring", i, j); });
    });
  }
  const double el = Seconds(t0);
  const std::string oracle = "reference/geometry: extended-precision quadrature of the defining integral";
  const auto row = [&](const char* name, const Worst& w, const OracleWatch& watch, const char* reason) {
    const std::string skip = watch.worst > kOracleAllowance
                                 ? "the oracle's own error estimate exceeds one tenth of the gate (" + watch.what + ")"
                                 : "";
    ck.Row(name, w.value, kGeometryGate, "<=", "relative", oracle, reason, w.where, el,
           {{"compared", static_cast<double>(w.count)}, {"oracle_relative_error_estimate", watch.worst}}, w.count > 0,
           skip);
  };
  row("mesh.volume", volume, w_volume, "largest relative error of a cell volume over seven meshes");
  row("mesh.area_r", area_r, w_area_r, "largest relative error of a radial face area");
  row("mesh.area_theta", area_theta, w_area_theta, "largest relative error of a conical face area off the axis");
  row("mesh.ring_length", ring, w_ring, "largest relative error of an edge ring length off the axis");
  row("mesh.area_phi", area_phi, w_section, "largest relative error of a meridian section area and of its side lengths");
  row("mesh.centroids", centroid, w_centroid,
      "largest relative error of a volume centroid (r, theta) or a face centroid (choice of number, item 21)");
  row("mesh.lever_arm_moments", lever, w_lever,
      "largest relative error of <R>, <R^2>, int R dA_phi, face lever arms (area mean, rms, line mean); <z> in units of <r>");
  row("mesh.pressure_identity_r", pr, w_pr,
      "int(1/r)dV against quadrature, and 2 p int(1/r)dV = p D(A_r) in units of p A_r (choice of number, item 21)");
  row("mesh.pressure_identity_theta", pt, w_pt,
      "int(cot/r)dV against quadrature, and p int(cot/r)dV = p D(A_theta), both in units of p times the larger "
      "conical face area, through the axis");
  row("mesh.cell_field_means", field, w_field,
      "cell means of B_r and B_theta from the face fluxes equal the volume mean of the stated interpolant (A2 item 2)");
  ck.Row("mesh.axis_exact_zero", static_cast<double>(axis_nonzero + axis_disagree), 0.0, "==", "count",
         "exact zero on the axis; the oracle classifies the same faces as collapsed",
         "axis faces or rings with a nonzero area, length, sine or lever arm, or classified differently by the oracle",
         "", el, {{"axis_objects_checked", static_cast<double>(axis_seen)}}, axis_seen > 0);
}

// ---------------------------------------------------------------------------
// mesh.sum_volume, mesh.sum_solid_angle: closed forms in long double
// ---------------------------------------------------------------------------
void Sums(Checker& ck, const std::vector<NamedMesh>& meshes) {
  const auto t0 = Clock::now();
  Worst vol, ang;
  for (const NamedMesh& nm : meshes) {
    const MeridianMesh& m = nm.mesh;
    const long double a = m.r_face_m().front(), b = m.r_face_m().back();
    const long double i1 = SineIntegral(m.theta_face_rad().front(), m.theta_face_rad().back());
    const long double exact_volume = (2.0L * kPiL / 3.0L) * (b - a) * (b * b + b * a + a * a) * i1;
    long double sum = 0.0L;
    for (int i = 0; i < m.nr(); ++i)
      for (int j = 0; j < m.ntheta(); ++j) sum += m.volume_m3(i, j);
    vol.Add(static_cast<double>(std::fabs((sum - exact_volume) / exact_volume)), [&] { return nm.name; });
    for (int i = 0; i <= m.nr(); ++i) {
      long double s = 0.0L;
      for (int j = 0; j < m.ntheta(); ++j) s += m.area_r_m2(i, j);
      const long double rf = m.r_face_m()[i];
      const long double exact = 2.0L * kPiL * i1;  // solid angle of the angular range
      ang.Add(static_cast<double>(std::fabs((s / (rf * rf) - exact) / exact)),
              [&] { return nm.name + " radial face row " + std::to_string(i); });
    }
  }
  const double el = Seconds(t0);
  ck.Row("mesh.sum_volume", vol.value, kGeometryGate, "<=", "relative",
         "closed form (2 pi/3) D(r^3) D(-cos theta), long double", "cell volumes add to the analytic shell volume",
         vol.where, el, {{"meshes", static_cast<double>(vol.count)}}, vol.count > 0);
  ck.Row("mesh.sum_solid_angle", ang.value, kGeometryGate, "<=", "relative",
         "closed form 2 pi D(-cos theta), long double",
         "radial face areas divided by r^2 add to the analytic solid angle, on every radial face row", ang.where, el,
         {{"rows", static_cast<double>(ang.count)}}, ang.count > 0);
}

// ---------------------------------------------------------------------------
// mesh.mirror_symmetry
// ---------------------------------------------------------------------------
void Mirror(Checker& ck, const std::vector<NamedMesh>& meshes) {
  const auto t0 = Clock::now();
  Worst w;
  for (const NamedMesh& nm : meshes) {
    if (!nm.mirror) continue;
    const MeridianMesh& m = nm.mesh;
    const int nr = m.nr(), nt = m.ntheta();
    std::vector<double> th(nt + 1);
    for (int k = 0; k <= nt; ++k) {
      const double t = m.theta_face_rad()[nt - k];
      // pi - theta, rounded; the poles map onto each other exactly.
      th[k] = t == 0.0 ? kPi : (t == kPi ? 0.0 : static_cast<double>(Supplement(t)));
    }
    auto mm = MeridianMesh::FromFaces(m.r_face_m(), th);
    if (!mm.ok()) throw std::runtime_error("mirrored mesh: " + mm.error().Describe());
    const MeridianMesh& q = mm.value();
    const auto rel = [](double a, double b) { return std::fabs(a - b) / std::max(std::fabs(a), std::fabs(b)); };
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nt; ++j) {
        const int jm = nt - 1 - j;
        const auto at = [&](const char* what) { return [&, what] { return At(nm.name, what, i, j); }; };
        w.Add(rel(m.volume_m3(i, j), q.volume_m3(i, jm)), at("volume"));
        w.Add(rel(m.area_phi_m2(i, j), q.area_phi_m2(i, jm)), at("section"));
        w.Add(rel(m.area_r_m2(i, j), q.area_r_m2(i, jm)), at("radial face"));
        w.Add(rel(m.mean_lever_arm_m(i, j), q.mean_lever_arm_m(i, jm)), at("<R>"));
        w.Add(rel(m.mean_lever_arm2_m2(i, j), q.mean_lever_arm2_m2(i, jm)), at("<R^2>"));
        w.Add(rel(m.radial_face_lever_arm_m(i, j), q.radial_face_lever_arm_m(i, jm)), at("radial face <R>"));
        w.Add(rel(m.radial_face_rms_lever_arm_m(i, j), q.radial_face_rms_lever_arm_m(i, jm)), at("radial face sqrt<R^2>"));
        w.Add(rel(m.radial_face_line_lever_arm_m(i, j), q.radial_face_line_lever_arm_m(i, jm)), at("radial face line <R>"));
        w.Add(rel(m.inv_r_integral_m2(i, j), q.inv_r_integral_m2(i, jm)), at("int 1/r"));
        // Odd under the reflection: int(cot/r) dV, in units of the larger conical
        // face area of the cell, and <z>, in units of <r>.
        w.Add(std::fabs(m.cot_over_r_integral_m2(i, j) + q.cot_over_r_integral_m2(i, jm)) /
                  std::max(m.area_theta_m2(i, j + 1), m.area_theta_m2(i, j)),
              at("int cot/r"));
        w.Add(std::fabs(m.mean_axial_m(i, j) + q.mean_axial_m(i, jm)) / m.mean_r_m(i), at("<z>"));
        // <theta> -> pi - <theta>, in units of pi.
        w.Add(std::fabs(m.centroid_theta_rad(j) + q.centroid_theta_rad(jm) - kPi) / kPi, at("<theta>"));
        // The two weights of the cell mean of B_theta are exchanged.
        const double f1 = 0.3 * m.area_theta_m2(i, j) + 0.1, f2 = -0.2 * m.area_theta_m2(i, j + 1) + 0.05;
        w.Add(std::fabs(m.cell_Btheta_T(i, j, f1, f2) - q.cell_Btheta_T(i, jm, f2, f1)) /
                  (std::fabs(m.cell_Btheta_T(i, j, std::fabs(f1), std::fabs(f2)))),
              at("<B_theta> weights"));
      }
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j <= nt; ++j) {
        const int jm = nt - j;
        if (m.axis_face(j)) {
          w.Add(q.axis_face(jm) && q.area_theta_m2(i, jm) == 0.0 ? 0.0 : 1.0,
                [&] { return At(nm.name, "axis face", i, j); });
          continue;
        }
        w.Add(rel(m.area_theta_m2(i, j), q.area_theta_m2(i, jm)), [&] { return At(nm.name, "conical face", i, j); });
        w.Add(rel(m.ring_length_m(i, j), q.ring_length_m(i, jm)), [&] { return At(nm.name, "ring", i, j); });
        w.Add(rel(m.conical_face_lever_arm_m(i, j), q.conical_face_lever_arm_m(i, jm)),
              [&] { return At(nm.name, "conical face <R>", i, j); });
        w.Add(rel(m.conical_face_rms_lever_arm_m(i, j), q.conical_face_rms_lever_arm_m(i, jm)),
              [&] { return At(nm.name, "conical face sqrt<R^2>", i, j); });
        w.Add(rel(m.conical_face_line_lever_arm_m(i, j), q.conical_face_line_lever_arm_m(i, jm)),
              [&] { return At(nm.name, "conical face line <R>", i, j); });
      }
  }
  ck.Row("mesh.mirror_symmetry", w.value, kGeometryGate, "<=", "relative", "the mesh reflected in the equatorial plane",
         "measures of a cell and of its mirror image on the mirrored mesh (faces pi - theta, rounded) agree within the "
         "geometry gate; bitwise identity is impossible because pi - theta is not representable (reading, item 21)",
         w.where, Seconds(t0), {{"compared", static_cast<double>(w.count)}}, w.count > 0);
}

// ---------------------------------------------------------------------------
// mesh.curl_divergence_exact: integer incidence
// ---------------------------------------------------------------------------
void CurlDivergence(Checker& ck, const std::vector<NamedMesh>& meshes, const MeridianMesh& slab) {
  const auto t0 = Clock::now();
  long nonzero = 0, cells = 0, refused = 0;
  std::mt19937_64 rng(2026121901);
  std::uniform_int_distribution<int> pick(-(1 << 20), 1 << 20);
  std::vector<const MeridianMesh*> list;
  for (const NamedMesh& nm : meshes)
    if (!nm.sampled) list.push_back(&nm.mesh);
  list.push_back(&slab);
  for (const MeridianMesh* m : list) {
    for (int start = 0; start < 2; ++start) {
      MeridianFluxes f = ZeroFluxes(*m);
      if (start == 1) {
        // Integer face fluxes that are themselves the curl of integer corner values.
        std::vector<double> psi(m->edges());
        for (int i = 0; i <= m->nr(); ++i)
          for (int j = 0; j <= m->ntheta(); ++j) psi[m->edge(i, j)] = m->axis_face(j) ? 7.0 : pick(rng);
        for (int i = 0; i <= m->nr(); ++i)
          for (int j = 0; j < m->ntheta(); ++j)
            f.flux_r[m->radial_face(i, j)] = psi[m->edge(i, j + 1)] - psi[m->edge(i, j)];
        for (int i = 0; i < m->nr(); ++i)
          for (int j = 0; j <= m->ntheta(); ++j)
            f.flux_theta[m->conical_face(i, j)] = -(psi[m->edge(i + 1, j)] - psi[m->edge(i, j)]);
      }
      for (int pass = 0; pass < 3; ++pass) {
        std::vector<double> emf(m->edges());
        for (int i = 0; i <= m->nr(); ++i)
          for (int j = 0; j <= m->ntheta(); ++j) emf[m->edge(i, j)] = m->axis_face(j) ? 0.0 : pick(rng);
        if (!ApplyEdgeVoltages(*m, emf, 1.0, &f).ok()) ++refused;
        for (int i = 0; i < m->nr(); ++i)
          for (int j = 0; j < m->ntheta(); ++j) {
            ++cells;
            if (CellFluxSum(*m, f, i, j) != 0.0) ++nonzero;
          }
      }
    }
  }
  ck.Row("mesh.curl_divergence_exact", static_cast<double>(nonzero + refused), 0.0, "==", "count",
         "identity: every edge enters two faces of a cell with opposite signs (integer voltages, exact arithmetic)",
         "cells with a nonzero signed flux sum after updates by integer edge voltages, plus refused updates", "",
         Seconds(t0), {{"cell_updates_checked", static_cast<double>(cells)}}, cells > 0);
}

// ---------------------------------------------------------------------------
// mesh.slab_measures: the Cartesian verification device, exact arithmetic
// ---------------------------------------------------------------------------
void Slab(Checker& ck, const MeridianMesh& s) {
  const auto t0 = Clock::now();
  long bad = 0, checked = 0;
  const auto expect = [&](double got, double want) {
    ++checked;
    if (got != want) ++bad;
  };
  const std::vector<double>& x = s.r_face_m();
  const std::vector<double>& y = s.theta_face_rad();
  expect(s.spherical() ? 1.0 : 0.0, 0.0);
  for (int i = 0; i < s.nr(); ++i)
    for (int j = 0; j < s.ntheta(); ++j) {
      const double dx = x[i + 1] - x[i], dy = y[j + 1] - y[j];
      expect(s.volume_m3(i, j), dx * dy);
      expect(s.area_phi_m2(i, j), dx * dy);
      expect(s.lever_section_m3(i, j), dx * dy);
      expect(s.area_r_m2(i, j), dy);
      expect(s.area_r_m2(i + 1, j), dy);
      expect(s.area_theta_m2(i, j), dx);
      expect(s.area_theta_m2(i, j + 1), dx);
      expect(s.meridian_length_r_m(i, j), dy);
      expect(s.meridian_length_theta_m(i), dx);
      expect(s.inv_r_integral_m2(i, j), 0.0);
      expect(s.cot_over_r_integral_m2(i, j), 0.0);
      expect(s.centroid_r_m(i), 0.5 * (x[i] + x[i + 1]));
      expect(s.centroid_theta_rad(j), 0.5 * (y[j] + y[j + 1]));
      expect(s.conical_face_centroid_r_m(i), 0.5 * (x[i] + x[i + 1]));
      expect(s.mean_lever_arm_m(i, j), 1.0);
      expect(s.mean_lever_arm2_m2(i, j), 1.0);
      expect(s.radial_face_lever_arm_m(i, j), 1.0);
      expect(s.conical_face_lever_arm_m(i, j), 1.0);
      expect(s.radial_face_rms_lever_arm_m(i, j), 1.0);
      expect(s.radial_face_line_lever_arm_m(i, j), 1.0);
      expect(s.conical_face_rms_lever_arm_m(i, j), 1.0);
      expect(s.conical_face_line_lever_arm_m(i, j), 1.0);
      // Cell means: B_x = (F- + F+)/(2 dy), B_y = (F- + F+)/(2 dx) for fluxes per unit depth.
      expect(s.cell_Br_T(i, j, 3.0 * dy, 5.0 * dy), 4.0);
      expect(s.cell_Btheta_T(i, j, -2.0 * dx, 6.0 * dx), 2.0);
    }
  for (int i = 0; i <= s.nr(); ++i)
    for (int j = 0; j <= s.ntheta(); ++j) {
      expect(s.ring_length_m(i, j), 1.0);
      expect(s.axis_face(j) ? 1.0 : 0.0, 0.0);
      expect(s.sin_face(j), 1.0);
    }
  // The flux-function helper is defined for the spherical mesh only.
  MeridianFluxes f = ZeroFluxes(s);
  const Status st = SetPoloidalFluxesFromPsi(s, [](double, double) { return 0.0; }, &f);
  expect(!st.ok() && st.error().code == Code::unsupported ? 1.0 : 0.0, 1.0);
  ck.Row("mesh.slab_measures", static_cast<double>(bad), 0.0, "==", "count",
         "exact values on a slab with dyadic faces (every operation is exact)",
         "slab measures, centroids, lever arms and cell means that differ from dx, dy, 1 and the midpoints", "",
         Seconds(t0), {{"checked", static_cast<double>(checked)}}, checked > 0);
}

// ---------------------------------------------------------------------------
// mesh.refusals
// ---------------------------------------------------------------------------
void Refusals(Checker& ck) {
  const auto t0 = Clock::now();
  long wrong = 0, cases = 0;
  const auto refused = [&](const Result<MeridianMesh>& r) {
    ++cases;
    if (r.ok() || r.error().code != Code::invalid_input) ++wrong;
  };
  const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
  const MeridianMeshSpec good{1.0, 2.0, 0.0, kPi, 4, 4, RadialSpacing::uniform};
  ++cases;
  if (!MeridianMesh::Create(good).ok()) ++wrong;  // the base case must be accepted
  const auto with = [&](const std::function<void(MeridianMeshSpec&)>& change) {
    MeridianMeshSpec s = good;
    change(s);
    refused(MeridianMesh::Create(s));
  };
  with([](MeridianMeshSpec& s) { s.nr = 0; });
  with([](MeridianMeshSpec& s) { s.ntheta = 0; });
  with([](MeridianMeshSpec& s) { s.nr = -3; });
  with([](MeridianMeshSpec& s) { s.nr = kMeridianMaxCellsPerDirection + 1; });
  with([](MeridianMeshSpec& s) { s.ntheta = kMeridianMaxCellsPerDirection + 1; });
  with([](MeridianMeshSpec& s) { s.r_min_m = 0.0; });
  with([](MeridianMeshSpec& s) { s.r_min_m = -1.0; });
  with([](MeridianMeshSpec& s) { s.r_max_m = 1.0; });
  with([](MeridianMeshSpec& s) { s.r_max_m = 0.5; });
  with([&](MeridianMeshSpec& s) { s.r_max_m = inf; });
  with([&](MeridianMeshSpec& s) { s.r_min_m = nan; });
  with([](MeridianMeshSpec& s) { s.theta_min_rad = -1e-3; });
  with([](MeridianMeshSpec& s) { s.theta_max_rad = 3.2; });
  with([](MeridianMeshSpec& s) { s.theta_max_rad = std::nextafter(kPi, 4.0); });
  with([](MeridianMeshSpec& s) { s.theta_min_rad = 1.0; s.theta_max_rad = 1.0; });
  with([&](MeridianMeshSpec& s) { s.theta_max_rad = nan; });
  refused(MeridianMesh::FromFaces({1.0}, {0.0, 1.0}));
  refused(MeridianMesh::FromFaces({1.0, 2.0}, {0.5}));
  refused(MeridianMesh::FromFaces({1.0, 1.0, 2.0}, {0.0, 1.0}));
  refused(MeridianMesh::FromFaces({2.0, 1.0}, {0.0, 1.0}));
  refused(MeridianMesh::FromFaces({0.0, 1.0}, {0.0, 1.0}));
  refused(MeridianMesh::FromFaces({1.0, nan}, {0.0, 1.0}));
  refused(MeridianMesh::FromFaces({1.0, 2.0}, {0.0, 1.0, 0.5}));
  refused(MeridianMesh::FromFaces({1.0, 2.0}, {-0.1, 1.0}));
  refused(MeridianMesh::FromFaces({1.0, 2.0}, {0.0, inf}));
  refused(MeridianMesh::CartesianFromFaces({0.0, 0.0}, {0.0, 1.0}));
  refused(MeridianMesh::CartesianFromFaces({0.0, 1.0}, {1.0, 0.0}));
  refused(MeridianMesh::CreateCartesian(0.0, 1.0, 0, 0.0, 1.0, 4));
  refused(MeridianMesh::CreateCartesian(1.0, 1.0, 4, 0.0, 1.0, 4));
  refused(MeridianMesh::CreateCartesian(0.0, 1.0, 4, 0.0, nan, 4));
  // Accepted on purpose: a slab may start at a negative or zero coordinate.
  ++cases;
  if (!MeridianMesh::CreateCartesian(-1.0, 0.0, 2, -2.0, 2.0, 2).ok()) ++wrong;
  ck.Row("mesh.refusals", static_cast<double>(wrong), 0.0, "==", "count", "the contract of meridian_mesh.hpp",
         "invalid mesh definitions that were not refused with invalid_input, or valid ones that were refused", "",
         Seconds(t0), {{"cases", static_cast<double>(cases)}}, cases > 0);
}

// ---------------------------------------------------------------------------
// induction.*: flux functions
// ---------------------------------------------------------------------------
// Each field: the flux function for the library in binary64, the same
// function and the field for the oracle in long double.
struct TestField {
  std::string name;
  std::function<double(double, double)> psi;        // library side, Psi(R, z) [Wb]
  Ref::FluxFunction psi_exact;                      // oracle side
  Ref::PoloidalFieldFunction B;                     // oracle side
};

std::vector<TestField> Fields(double scale_m) {
  std::vector<TestField> out;
  // Uniform axial field: Psi = pi R^2 B_z.
  const double bz = 2.0e-3;
  out.push_back({"uniform_axial", [bz](double R, double) { return kPi * R * R * bz; },
                 [bz](long double R, long double z) { return Ref::UniformAxialPsi(bz, R, z); },
                 [bz](const Ref::MeridianPoint& p) { return Ref::UniformAxialField(bz, p); }});
  // Dipole: Psi = Psi0 a R^2 / r^3  (Psi0 [Wb], a [m]);
  //   B_r = Psi0 a cos(theta) / (pi r^3),  B_theta = Psi0 a sin(theta) / (2 pi r^3).
  const double psi0 = 3.0, a = scale_m;
  out.push_back({"dipole",
                 [psi0, a](double R, double z) {
                   const double r2 = R * R + z * z;
                   return psi0 * a * R * R / (r2 * std::sqrt(r2));
                 },
                 [psi0, a](long double R, long double z) {
                   const long double r2 = R * R + z * z;
                   return static_cast<long double>(psi0) * a * R * R / (r2 * std::sqrt(r2));
                 },
                 [psi0, a](const Ref::MeridianPoint& p) {
                   Ref::PoloidalField b;
                   const long double r3 = p.r * p.r * p.r;
                   b.B_r = static_cast<long double>(psi0) * a * p.cos_theta / (kPiL * r3);
                   b.B_theta = static_cast<long double>(psi0) * a * p.sin_theta / (2.0L * kPiL * r3);
                   return b;
                 }});
  // Compact loops (reference/geometry, ring_fields.hpp): one off the axis and
  // one overlapping it.  Psi = A (R/a)^2 (1 - rho^2)^m inside rho < 1.
  for (int which = 0; which < 2; ++which) {
    Ref::CompactFluxLoop loop;
    loop.amplitude_Wb = 1.5L;
    loop.exponent = 8;
    if (which == 0) {
      loop.R0_m = 1.1L * scale_m;
      loop.z0_m = 0.6L * scale_m;
      loop.radius_m = 0.35L * scale_m;
    } else {
      loop.R0_m = 0.2L * scale_m;
      loop.z0_m = 1.5L * scale_m;
      loop.radius_m = 0.4L * scale_m;
    }
    const double A = static_cast<double>(loop.amplitude_Wb), R0 = static_cast<double>(loop.R0_m),
                 z0 = static_cast<double>(loop.z0_m), rad = static_cast<double>(loop.radius_m);
    const int m = loop.exponent;
    out.push_back({which == 0 ? "loop_off_axis" : "loop_on_axis",
                   [A, R0, z0, rad, m](double R, double z) {
                     const double rho2 = ((R - R0) * (R - R0) + (z - z0) * (z - z0)) / (rad * rad);
                     if (rho2 >= 1.0) return 0.0;
                     return A * (R / rad) * (R / rad) * std::pow(1.0 - rho2, m);
                   },
                   [loop](long double R, long double z) { return Ref::CompactLoopPsi(loop, R, z); },
                   [loop](const Ref::MeridianPoint& p) { return Ref::CompactLoopField(loop, p); }});
  }
  return out;
}

void PsiInitialisation(Checker& ck, const std::vector<NamedMesh>& meshes) {
  const auto t0 = Clock::now();
  Worst imbalance, quad;
  long guard = 0, refused = 0, not_converged = 0;
  double oracle_worst = 0.0, routes_worst = 0.0;
  // The oracle's adaptive integral can miss a feature that is narrower than
  // the spacing of its first sample points (reference/geometry/README.md).
  // 64 initial panels of 12 points place a sample at least every 0.1 % of a
  // face; the compact loops below are wider than 1 % of the longest face of
  // these meshes.  As a second guard the quadrature is compared with the
  // oracle's own corner difference of Psi (a different route).
  Ref::QuadratureControl control;
  control.rel_tol = 0.0L;
  control.rel_tol_l1 = 1e-15L;
  control.initial_panels = 64;
  control.max_evaluations = 50000000;
  for (const NamedMesh& nm : meshes) {
    if (nm.sampled || nm.name == "heliosphere") continue;  // metre-scale meshes: unit_shell, hemisphere, sector, graded
    const MeridianMesh& m = nm.mesh;
    for (const TestField& fld : Fields(1.0)) {
      MeridianFluxes f = ZeroFluxes(m);
      const Status st = SetPoloidalFluxesFromPsi(m, fld.psi, &f);
      if (!st.ok()) {
        ++refused;
        continue;
      }
      const FluxImbalance im = MeasureFluxImbalance(m, f);
      if (im.nonzero_on_zero_scale) ++guard;
      imbalance.Add(im.max_relative, [&] { return nm.name + " " + fld.name + " cell " + std::to_string(im.worst_cell); });
      // Quadrature of B.n over every face.  A face that the field barely
      // touches cannot meet a tolerance relative to its own tiny flux; it is
      // integrated again with an absolute tolerance of 1e-18 of the largest
      // corner value of Psi, far below one tenth of the gate.
      long double psi_scale = 0.0L;
      for (int i = 0; i <= m.nr(); ++i)
        for (int j = 0; j <= m.ntheta(); ++j)
          psi_scale = std::max(psi_scale, std::fabs(Ref::FluxFunctionAtCorner(fld.psi_exact, m.r_face_m()[i],
                                                                              m.theta_face_rad()[j])));
      const auto with_floor = [&control](long double scale) {
        Ref::QuadratureControl k = control;
        k.abs_tol = 1e-18L * scale;
        return k;
      };
      std::vector<long double> qr(m.radial_faces()), qt(m.conical_faces());
      long double largest = 0.0L, worst_estimate = 0.0L, routes = 0.0L;
      for (int i = 0; i <= m.nr(); ++i)
        for (int j = 0; j < m.ntheta(); ++j) {
          const Ref::RadialFace face{m.r_face_m()[i], m.theta_face_rad()[j], m.theta_face_rad()[j + 1]};
          Ref::QuadratureResult q = Ref::IntegrateRadialFaceFlux(face, fld.B, control);
          if (!q.converged()) q = Ref::IntegrateRadialFaceFlux(face, fld.B, with_floor(psi_scale));
          if (!q.converged()) ++not_converged;
          qr[m.radial_face(i, j)] = q.estimate;
          largest = std::max(largest, q.l1);
          worst_estimate = std::max(worst_estimate, q.abs_error);
          routes = std::max(routes, std::fabs(q.estimate - Ref::RadialFaceFluxFromPsi(fld.psi_exact, face)));
        }
      for (int i = 0; i < m.nr(); ++i)
        for (int j = 0; j <= m.ntheta(); ++j) {
          const Ref::AngularFace face{m.theta_face_rad()[j], m.r_face_m()[i], m.r_face_m()[i + 1]};
          Ref::QuadratureResult q = Ref::IntegrateAngularFaceFlux(face, fld.B, control);
          if (!q.converged()) q = Ref::IntegrateAngularFaceFlux(face, fld.B, with_floor(psi_scale));
          if (!q.converged()) ++not_converged;
          qt[m.conical_face(i, j)] = q.estimate;
          largest = std::max(largest, q.l1);
          worst_estimate = std::max(worst_estimate, q.abs_error);
          routes = std::max(routes, std::fabs(q.estimate - Ref::AngularFaceFluxFromPsi(fld.psi_exact, face)));
        }
      if (!(largest > 0.0L)) continue;  // the field does not reach this mesh
      oracle_worst = std::max(oracle_worst, static_cast<double>(worst_estimate / largest));
      routes_worst = std::max(routes_worst, static_cast<double>(routes / largest));
      for (int i = 0; i <= m.nr(); ++i)
        for (int j = 0; j < m.ntheta(); ++j)
          quad.Add(Scaled(f.flux_r[m.radial_face(i, j)], qr[m.radial_face(i, j)], largest),
                   [&] { return At(nm.name + " " + fld.name, "radial face", i, j); });
      for (int i = 0; i < m.nr(); ++i)
        for (int j = 0; j <= m.ntheta(); ++j)
          quad.Add(Scaled(f.flux_theta[m.conical_face(i, j)], qt[m.conical_face(i, j)], largest),
                   [&] { return At(nm.name + " " + fld.name, "conical face", i, j); });
    }
  }
  const double el = Seconds(t0);
  ck.Row("induction.psi_initial_imbalance", imbalance.value, kInitialImbalanceGate, "<=", "relative",
         "identity: corner differences of Psi telescope",
         "largest |signed flux sum| / (sum of |face flux|) of a cell after initialisation from Psi; four fields, four meshes",
         imbalance.where, el,
         {{"cases", static_cast<double>(imbalance.count)},
          {"refused", static_cast<double>(refused)},
          {"nonzero_sum_on_zero_scale", static_cast<double>(guard)}},
         imbalance.count > 0 && refused == 0 && guard == 0);
  const std::string skip =
      (oracle_worst > 0.1 * kFaceFluxGate || routes_worst > 0.1 * kFaceFluxGate || not_converged > 0)
          ? "the oracle did not reach one tenth of the gate on every face (error estimate, or its two routes disagree)"
          : "";
  ck.Row("induction.psi_face_flux_quadrature", quad.value, kFaceFluxGate, "<=", "relative",
         "reference/geometry: quadrature of B.n over the face, analytic field",
         "largest |face flux from Psi - quadrature| / (largest unsigned face flux of the mesh) (choice of number, item 21)",
         quad.where, el,
         {{"faces", static_cast<double>(quad.count)},
          {"oracle_error_estimate_over_largest_flux", oracle_worst},
          {"oracle_quadrature_minus_corner_difference_over_largest_flux", routes_worst},
          {"faces_not_converged", static_cast<double>(not_converged)}},
         quad.count > 0 && refused == 0, skip);
}

// ---------------------------------------------------------------------------
// induction.stokes_arbitrary_voltages, divergence_unchanged, reversed_orientation
// ---------------------------------------------------------------------------
// Sign with which the edge ring bounding a face on the side `outward` is
// traversed when the face is circulated right-handedly about its normal:
// the traversal direction is  normal x outward,  and the sign is its
// component along +phi.  Vectors are components along (r, theta, phi).
int RingSign(const std::array<int, 3>& normal, const std::array<int, 3>& outward) {
  const std::array<int, 3> t = {normal[1] * outward[2] - normal[2] * outward[1],
                                normal[2] * outward[0] - normal[0] * outward[2],
                                normal[0] * outward[1] - normal[1] * outward[0]};
  return t[2];
}

std::vector<double> RandomVoltages(const MeridianMesh& m, std::mt19937_64& rng, double amplitude) {
  std::uniform_real_distribution<double> u(-amplitude, amplitude);
  std::vector<double> e(m.edges());
  for (int i = 0; i <= m.nr(); ++i)
    for (int j = 0; j <= m.ntheta(); ++j) e[m.edge(i, j)] = m.axis_face(j) ? 0.0 : u(rng);
  return e;
}

void Stokes(Checker& ck, const std::vector<NamedMesh>& meshes) {
  const auto t0 = Clock::now();
  Worst stokes, drift, instant;
  long refused = 0, reversed_bad = 0, reversed_checked = 0;
  std::mt19937_64 rng(2026121902);
  // Orientation from the cross product, once.
  const std::array<int, 3> r_hat = {1, 0, 0}, th_hat = {0, 1, 0};
  const int radial_plus = RingSign(r_hat, {0, 1, 0});     // ring at theta_+ of a radial face
  const int radial_minus = RingSign(r_hat, {0, -1, 0});   // ring at theta_-
  const int conical_plus = RingSign(th_hat, {1, 0, 0});   // ring at r_+ of a conical face
  const int conical_minus = RingSign(th_hat, {-1, 0, 0}); // ring at r_-
  for (const NamedMesh& nm : meshes) {
    if (nm.sampled || nm.name == "heliosphere") continue;
    const MeridianMesh& m = nm.mesh;
    const std::vector<TestField> fields = Fields(1.0);
    MeridianFluxes f = ZeroFluxes(m);
    if (!SetPoloidalFluxesFromPsi(m, fields[1].psi, &f).ok()) {  // the dipole
      ++refused;
      continue;
    }
    const MeridianFluxes initial = f;
    // Cell sums of the initial state (the drift is measured against them).
    std::vector<double> sum0(m.cells());
    for (int i = 0; i < m.nr(); ++i)
      for (int j = 0; j < m.ntheta(); ++j) sum0[m.cell(i, j)] = CellFluxSum(m, f, i, j);
    const double amplitude = 40.0;  // V; dt * amplitude is comparable with the dipole fluxes
    for (int step = 0; step < 200; ++step) {
      const std::vector<double> e = RandomVoltages(m, rng, amplitude);
      const double dt = step % 2 == 0 ? 0.37 : -0.011;
      const MeridianFluxes before = f;
      if (!ApplyEdgeVoltages(m, e, dt, &f).ok()) {
        ++refused;
        break;
      }
      if (step < 3) {
        // d(flux)/dt = -(circulation of E); circulation from the cross-product signs.
        for (int i = 0; i <= m.nr(); ++i)
          for (int j = 0; j < m.ntheta(); ++j) {
            const long double ep = e[m.edge(i, j + 1)], em = e[m.edge(i, j)];
            const long double circ = radial_plus * ep + radial_minus * em;
            const long double old = before.flux_r[m.radial_face(i, j)];
            const long double want = old - static_cast<long double>(dt) * circ;
            const long double operands = std::fabs(old) + std::fabs(static_cast<long double>(dt)) * (std::fabs(ep) + std::fabs(em));
            if (operands > 0.0L)
              stokes.Add(Scaled(f.flux_r[m.radial_face(i, j)], want, operands),
                         [&] { return At(nm.name, "radial face", i, j); });
          }
        for (int i = 0; i < m.nr(); ++i)
          for (int j = 0; j <= m.ntheta(); ++j) {
            const long double ep = e[m.edge(i + 1, j)], em = e[m.edge(i, j)];
            const long double circ = conical_plus * ep + conical_minus * em;
            const long double old = before.flux_theta[m.conical_face(i, j)];
            const long double want = old - static_cast<long double>(dt) * circ;
            const long double operands = std::fabs(old) + std::fabs(static_cast<long double>(dt)) * (std::fabs(ep) + std::fabs(em));
            if (operands > 0.0L)
              stokes.Add(Scaled(f.flux_theta[m.conical_face(i, j)], want, operands),
                         [&] { return At(nm.name, "conical face", i, j); });
            else if (f.flux_theta[m.conical_face(i, j)] != 0.0)
              stokes.Add(1.0, [&] { return At(nm.name, "axis face carries flux", i, j); });
          }
      }
      // Drift and instantaneous imbalance after this update.
      double largest_unsigned = 0.0, largest_sum = 0.0;
      for (int i = 0; i < m.nr(); ++i)
        for (int j = 0; j < m.ntheta(); ++j) {
          const double s = CellFluxSum(m, f, i, j);
          const double scale = std::fabs(f.flux_r[m.radial_face(i + 1, j)]) + std::fabs(f.flux_r[m.radial_face(i, j)]) +
                               std::fabs(f.flux_theta[m.conical_face(i, j + 1)]) +
                               std::fabs(f.flux_theta[m.conical_face(i, j)]);
          largest_unsigned = std::max(largest_unsigned, scale);
          largest_sum = std::max(largest_sum, std::fabs(s));
          if (scale > 0.0)
            drift.Add(std::fabs(s - sum0[m.cell(i, j)]) / scale,
                      [&] { return At(nm.name, "cell", i, j) + " after update " + std::to_string(step + 1); });
        }
      if (largest_unsigned > 0.0)
        instant.Add(largest_sum / largest_unsigned, [&] { return nm.name + " after update " + std::to_string(step + 1); });
    }
    // Reversed orientation: opposite voltages, and the opposite time step,
    // give exactly the opposite change (from zero fluxes).
    const std::vector<double> e = RandomVoltages(m, rng, amplitude);
    std::vector<double> neg(e.size());
    for (std::size_t k = 0; k < e.size(); ++k) neg[k] = -e[k];
    MeridianFluxes a = ZeroFluxes(m), b = ZeroFluxes(m), c = ZeroFluxes(m);
    if (!ApplyEdgeVoltages(m, e, 0.37, &a).ok() || !ApplyEdgeVoltages(m, neg, 0.37, &b).ok() ||
        !ApplyEdgeVoltages(m, e, -0.37, &c).ok()) {
      ++refused;
    } else {
      for (std::size_t k = 0; k < a.flux_r.size(); ++k) {
        reversed_checked += 2;
        if (a.flux_r[k] != -b.flux_r[k]) ++reversed_bad;
        if (a.flux_r[k] != -c.flux_r[k]) ++reversed_bad;
      }
      for (std::size_t k = 0; k < a.flux_theta.size(); ++k) {
        reversed_checked += 2;
        if (a.flux_theta[k] != -b.flux_theta[k]) ++reversed_bad;
        if (a.flux_theta[k] != -c.flux_theta[k]) ++reversed_bad;
      }
      // The toroidal flux is not touched by the poloidal update.
      for (std::size_t k = 0; k < a.flux_phi.size(); ++k)
        if (a.flux_phi[k] != 0.0) ++reversed_bad;
    }
    (void)initial;
  }
  const double el = Seconds(t0);
  ck.Row("induction.stokes_arbitrary_voltages", stokes.value, kRoundoffGate, "<=", "relative",
         "Stokes' theorem; orientation from (normal) x (outward), long double",
         "largest |flux after update - (flux - dt * circulation)| / (summed absolute operands), arbitrary signed voltages "
         "and both signs of dt (choice of number for round-off, item 21)",
         stokes.where, el, {{"faces", static_cast<double>(stokes.count)}, {"refused", static_cast<double>(refused)}},
         stokes.count > 0 && refused == 0);
  ck.Row("induction.divergence_unchanged", drift.value, kDriftGate, "<=", "relative",
         "identity: an update by edge voltages cannot change the signed flux sum of a cell",
         "largest drift of a cell's signed flux sum / its sum of |face flux| over 200 random updates; the instantaneous "
         "imbalance / largest sum of unsigned fluxes is `instantaneous` and must be <= 1e-10",
         drift.where, el,
         {{"cell_updates", static_cast<double>(drift.count)}, {"instantaneous", instant.value}, {"instantaneous_gate", kInstantGate}},
         drift.count > 0 && refused == 0 && instant.value <= kInstantGate);
  ck.Row("induction.reversed_orientation", static_cast<double>(reversed_bad), 0.0, "==", "count",
         "exact antisymmetry of the update",
         "face fluxes that are not exactly opposite for opposite voltages or for the opposite time step", "", el,
         {{"checked", static_cast<double>(reversed_checked)}}, reversed_checked > 0 && refused == 0);
}

// ---------------------------------------------------------------------------
// induction.axis_voltage_refused, induction.axis_gauge_refused
// ---------------------------------------------------------------------------
bool SameFluxes(const MeridianFluxes& a, const MeridianFluxes& b) {
  return a.flux_r == b.flux_r && a.flux_theta == b.flux_theta && a.flux_phi == b.flux_phi;
}

void AxisRules(Checker& ck, const MeridianMesh& shell) {
  const auto t0 = Clock::now();
  const std::vector<TestField> fields = Fields(1.0);
  long wrong = 0, cases = 0;
  MeridianFluxes f = ZeroFluxes(shell);
  if (!SetPoloidalFluxesFromPsi(shell, fields[1].psi, &f).ok()) ++wrong;
  for (std::size_t k = 0; k < f.flux_phi.size(); ++k) f.flux_phi[k] = 1e-3 * static_cast<double>(k % 7);
  const MeridianFluxes keep = f;
  std::mt19937_64 rng(2026121903);
  const std::vector<double> good = RandomVoltages(shell, rng, 5.0);
  const auto refused_unchanged = [&](const std::vector<double>& e, double dt) {
    ++cases;
    MeridianFluxes g = keep;
    const Status st = ApplyEdgeVoltages(shell, e, dt, &g);
    if (st.ok() || st.error().code != Code::invalid_input || !SameFluxes(g, keep)) ++wrong;
  };
  // A nonzero voltage on an axis edge, at either pole and at any radius.
  for (int j : {0, shell.ntheta()})
    for (int i : {0, shell.nr() / 2, shell.nr()}) {
      std::vector<double> e = good;
      e[shell.edge(i, j)] = 1e-300;
      refused_unchanged(e, 0.5);
      e[shell.edge(i, j)] = -3.0;
      refused_unchanged(e, 0.5);
    }
  // Non-finite voltage, non-finite time step, wrong shape.
  {
    std::vector<double> e = good;
    e[shell.edge(3, 5)] = std::numeric_limits<double>::quiet_NaN();
    refused_unchanged(e, 0.5);
    e[shell.edge(3, 5)] = std::numeric_limits<double>::infinity();
    refused_unchanged(e, 0.5);
    refused_unchanged(good, std::numeric_limits<double>::infinity());
    e = good;
    e.pop_back();
    refused_unchanged(e, 0.5);
  }
  // The accepted case leaves the axis faces at exactly zero flux.
  ++cases;
  {
    MeridianFluxes g = keep;
    if (!ApplyEdgeVoltages(shell, good, 0.5, &g).ok()) ++wrong;
    for (int i = 0; i < shell.nr(); ++i)
      for (int j : {0, shell.ntheta()})
        if (g.flux_theta[shell.conical_face(i, j)] != 0.0) ++wrong;
    if (g.flux_phi != keep.flux_phi) ++wrong;
  }
  ck.Row("induction.axis_voltage_refused", static_cast<double>(wrong), 0.0, "==", "count",
         "the contract of meridian_induction.hpp",
         "updates with a nonzero axis voltage, a non-finite value or a wrong shape that were accepted or changed the "
         "fluxes; accepted updates that left flux on an axis face",
         "", Seconds(t0), {{"cases", static_cast<double>(cases)}}, cases > 0);

  const auto t1 = Clock::now();
  wrong = 0;
  cases = 0;
  const auto psi_refused = [&](const std::function<double(double, double)>& psi) {
    ++cases;
    MeridianFluxes g = keep;
    const Status st = SetPoloidalFluxesFromPsi(shell, psi, &g);
    if (st.ok() || st.error().code != Code::invalid_input || !SameFluxes(g, keep)) ++wrong;
  };
  psi_refused([](double R, double z) { return R * R + 1e-9 * z; });               // varies along both axis segments
  psi_refused([](double R, double z) { return R * R + (z > 0.0 ? z : 0.0); });    // varies along the northern segment only
  psi_refused([](double R, double z) { return R * R + (z < 0.0 ? z * z : 0.0); });  // the southern segment only
  psi_refused([](double R, double) { return R > 0.5 ? std::numeric_limits<double>::quiet_NaN() : R; });  // not finite
  // A gauge constant on the axis is accepted, also a different one on each
  // segment (the two axis segments of a shell are not connected), and gives
  // exactly zero flux through the collapsed faces.
  for (int variant = 0; variant < 2; ++variant) {
    ++cases;
    MeridianFluxes g = keep;
    const Status st = SetPoloidalFluxesFromPsi(
        shell, [variant](double R, double z) { return kPi * R * R * 1e-3 + (variant == 0 ? 4.0 : (z > 0.0 ? 4.0 : -2.5)); },
        &g);
    if (!st.ok()) {
      ++wrong;
      continue;
    }
    for (int i = 0; i < shell.nr(); ++i)
      for (int j : {0, shell.ntheta()})
        if (g.flux_theta[shell.conical_face(i, j)] != 0.0) ++wrong;
    if (g.flux_phi != keep.flux_phi) ++wrong;  // the toroidal flux is left unchanged
  }
  // Wrong shapes are refused.
  ++cases;
  {
    MeridianFluxes g = keep;
    g.flux_r.pop_back();
    const Status st = SetPoloidalFluxesFromPsi(shell, fields[0].psi, &g);
    if (st.ok() || st.error().code != Code::invalid_input) ++wrong;
  }
  ck.Row("induction.axis_gauge_refused", static_cast<double>(wrong), 0.0, "==", "count",
         "the contract of meridian_induction.hpp",
         "flux functions that vary along the axis or are not finite and were accepted or changed the fluxes; gauge "
         "constants on the axis that were refused or left flux on a collapsed face",
         "", Seconds(t1), {{"cases", static_cast<double>(cases)}}, cases > 0);
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  auto ctx = RunContext::Open(args.value().get("group-dir"), args.value().get("group"),
                              args.value().get("test-name", "kernel"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Checker ck{&ctx.value()};
  try {
    const std::vector<NamedMesh> meshes = Meshes();
    // Slab with dyadic faces: every product and difference below is exact.
    auto slab = MeridianMesh::CartesianFromFaces({-0.5, -0.25, 0.0, 0.125, 0.5, 1.0, 2.0}, {0.0, 0.0625, 0.25, 0.5, 1.5});
    if (!slab.ok()) throw std::runtime_error("slab: " + slab.error().Describe());
    MeasuresAgainstOracle(ck, meshes);
    Sums(ck, meshes);
    Mirror(ck, meshes);
    CurlDivergence(ck, meshes, slab.value());
    Slab(ck, slab.value());
    Refusals(ck);
    PsiInitialisation(ck, meshes);
    Stokes(ck, meshes);
    AxisRules(ck, meshes.front().mesh);
  } catch (const std::exception& e) {
    // An exception is an infrastructure failure of this test, never a FAIL of
    // the code under test: the rows not yet written stay missing and the
    // group receipt reports them.
    std::cerr << "ERROR: " << e.what() << '\n';
    return 2;
  }
  return ck.not_pass ? 1 : 0;
}
