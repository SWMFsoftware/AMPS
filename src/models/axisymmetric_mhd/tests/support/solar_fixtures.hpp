// tests/support/solar_fixtures.hpp
//
// Thin adapters shared by the stage B test programs (DECISIONS.md items 30
// and 31).  Nothing here computes physics of its own:
//   * SolarMesh / ExtendedSolarMesh   the meshes of definition 1;
//   * SolarOptions                    the solver options every solar run uses;
//   * Decorated                       a problem that forwards every call to a
//     production pack problem and lets a fixture change stated parts of the
//     data (a tag fraction, a density in one cell, the reference flux): the
//     solver under test and the pack stay the production ones;
//   * scaled differences of primitives (definition 2) and small helpers.
#pragma once

#include <cmath>
#include <cstring>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "support/row_writer.hpp"

namespace AMPS::MHD::TestSupport {

// Definition 1: 2.5 to 50 solar radii, logarithmic radial faces, uniform
// theta from the axis to `theta_max` (the equator for the hemisphere).
inline MeridianMesh SolarMesh(int nr, int ntheta, double theta_max_rad = 0.5 * kPi) {
  MeridianMeshSpec s;
  s.r_min_m = 2.5 * Solar::kSolarRadius_m;
  s.r_max_m = 50.0 * Solar::kSolarRadius_m;
  s.theta_min_rad = 0.0;
  s.theta_max_rad = theta_max_rad;
  s.nr = nr;
  s.ntheta = ntheta;
  s.spacing = RadialSpacing::logarithmic;
  return Take(MeridianMesh::Create(s), "solar mesh");
}

// Definition 1, the extended mesh: every radial face of SolarMesh(nr, ...)
// is kept bit for bit, and whole cells of the same ratio are appended until
// the outer radius is at least `r_outer_min_m` (60 solar radii in item 30).
inline MeridianMesh ExtendedSolarMesh(int nr, int ntheta, double r_outer_min_m, double theta_max_rad = 0.5 * kPi) {
  const MeridianMesh base = SolarMesh(nr, ntheta, theta_max_rad);
  std::vector<double> r = base.r_face_m();
  const double r_min = r.front(), ratio = r.back() / r.front();
  for (int k = 1; r.back() < r_outer_min_m; ++k) {
    Require(k <= 4 * nr, "the extended mesh needs an unreasonable number of cells");
    r.push_back(r_min * std::pow(ratio, static_cast<double>(nr + k) / nr));
  }
  return Take(MeridianMesh::FromFaces(r, base.theta_face_rad()), "extended solar mesh");
}

// The options of a solar wind run: superfast inflow at the base, outgoing
// boundary at the outer radius, axis and mirror equator, point-mass gravity,
// the wind's heating, five-point quadrature of the initial data (reading i)
// and the polar source at the face centroid (reading k).
inline MeridianOptions SolarOptions(const Solar::WindParameters& w, bool subtract) {
  MeridianOptions o;
  o.face.gamma = w.gamma;
  o.face.mu0 = w.mu0;
  o.inner = MeridianBoundary::inflow;
  o.outer = MeridianBoundary::outflow;
  o.lower = MeridianBoundary::axis;
  o.upper = MeridianBoundary::reflect;
  o.gm_m3_s2 = w.gm_m3_s2;
  o.heating = true;
  o.quadrature_points = 5;
  o.polar_source_at_face_centroid = true;
  o.subtract_equilibrium = subtract;
  return o;
}
// The same for the static control: analytic exterior at both radii, no heating.
inline MeridianOptions StaticOptions(const Solar::WindParameters& w, bool subtract) {
  MeridianOptions o = SolarOptions(w, subtract);
  o.inner = o.outer = MeridianBoundary::exterior;
  o.heating = false;
  return o;
}

// A problem that forwards to `base` and applies the fixture's hooks.
class Decorated final : public MeridianProblem {
 public:
  using StateHook = std::function<void(const MeridianPoint&, MeridianState*)>;
  using FaceHook = std::function<void(const MeridianBoundaryFace&, MeridianState*)>;
  explicit Decorated(std::shared_ptr<const MeridianProblem> base) : base_(std::move(base)) {}
  std::string name_suffix;       // appended to Name()
  std::string quiet_suffix;      // appended to QuietName()
  StateHook state;               // applied to State()
  StateHook quiet;               // applied to QuietState()
  FaceHook inflow;               // applied to InflowState()
  double reference_scale = 1.0;  // factor on the reference mass flux
  int has_reference = -1;        // -1: as the base; 0 / 1: forced
  std::vector<double> breakpoints;  // added to the base's radial breakpoints (a fixture's own edges)

  std::string Name() const override { return base_->Name() + name_suffix; }
  bool InitialDataContainJump() const override { return base_->InitialDataContainJump(); }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    auto s = base_->State(at);
    if (s.ok() && state) state(at, &s.value());
    return s;
  }
  Result<double> PsiWb(const MeridianPoint& at) const override { return base_->PsiWb(at); }
  Result<double> BoundaryVoltageV(const MeridianPoint& at) const override { return base_->BoundaryVoltageV(at); }
  Result<MeridianState> QuietState(const MeridianPoint& at) const override {
    auto s = base_->QuietState(at);
    if (s.ok() && quiet) quiet(at, &s.value());
    return s;
  }
  Result<double> QuietPsiWb(const MeridianPoint& at) const override { return base_->QuietPsiWb(at); }
  Result<double> QuietBoundaryVoltageV(const MeridianPoint& at) const override { return base_->QuietBoundaryVoltageV(at); }
  std::string QuietName() const override { return base_->QuietName() + quiet_suffix; }
  bool HasReferenceMassFlux() const override { return has_reference < 0 ? base_->HasReferenceMassFlux() : has_reference != 0; }
  Result<double> ReferenceMassFluxKgS(const MeridianFaceBox& face) const override {
    auto v = base_->ReferenceMassFluxKgS(face);
    if (v.ok()) v.value() *= reference_scale;
    return v;
  }
  Result<MeridianState> InflowState(const MeridianBoundaryFace& face) const override {
    auto s = base_->InflowState(face);
    if (s.ok() && inflow) inflow(face, &s.value());
    return s;
  }
  Result<double> HeatingW(const MeridianCellBox& cell) const override { return base_->HeatingW(cell); }
  std::vector<double> RadialBreakpoints() const override {
    std::vector<double> b = base_->RadialBreakpoints();
    b.insert(b.end(), breakpoints.begin(), breakpoints.end());
    return b;
  }

 private:
  std::shared_ptr<const MeridianProblem> base_;
};

inline bool SameBits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}
// Equal as numbers (so that +0 and -0 count as equal; a NaN never does).
inline bool SameValues(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) return false;
  for (std::size_t n = 0; n < a.size(); ++n)
    if (!(a[n] == b[n])) return false;
  return true;
}
inline bool SameSolution(const MeridianSolution& a, const MeridianSolution& b, bool bits) {
  const auto same = [bits](const std::vector<double>& x, const std::vector<double>& y) { return bits ? SameBits(x, y) : SameValues(x, y); };
  bool ok = same(a.mass, b.mass) && same(a.pr, b.pr) && same(a.ptheta, b.ptheta) && same(a.lz, b.lz) && same(a.etot, b.etot) &&
            same(a.fluxes.flux_r, b.fluxes.flux_r) && same(a.fluxes.flux_theta, b.fluxes.flux_theta) &&
            same(a.fluxes.flux_phi, b.fluxes.flux_phi);
  for (int q = 0; q < kMeridianMaxTags; ++q) ok = ok && same(a.tag_mass[q], b.tag_mass[q]);
  return ok;
}

// Largest scaled difference of the primitives of two states on the same mesh
// (definition 2): density, pressure and field by the quiet values at the
// cell's radius, velocity by `speed_scale`.  A zero quiet field is its own
// scale: the difference must then be exactly zero, and a nonzero one counts
// as infinite.
struct ScaledDifference {
  Worst rho, p, v, B;
  double largest() const { return std::fmax(std::fmax(rho.value, p.value), std::fmax(v.value, B.value)); }
};
inline ScaledDifference Compare(const MeridianMesh& mesh, const MeridianPrimitives& a, const MeridianPrimitives& b,
                                const std::function<Solar::RadialProfile(double)>& quiet_at, double speed_scale) {
  ScaledDifference d;
  for (int i = 0; i < mesh.nr(); ++i) {
    const double r = std::sqrt(mesh.r_face_m()[i] * mesh.r_face_m()[i + 1]);
    const Solar::RadialProfile q = quiet_at(r);
    for (int j = 0; j < mesh.ntheta(); ++j) {
      const std::size_t c = mesh.cell(i, j);
      const auto where = [i, j] { return "cell (" + std::to_string(i) + ", " + std::to_string(j) + ")"; };
      const double R = mesh.mean_lever_arm2_m2(i, j) > 0.0 ? std::sqrt(mesh.mean_lever_arm2_m2(i, j)) : 0.0;
      d.rho.Add(std::fabs(a.rho[c] - b.rho[c]) / q.rho, where);
      d.p.Add(std::fabs(a.p[c] - b.p[c]) / q.p, where);
      const double dv = std::fmax(std::fmax(std::fabs(a.v_r[c] - b.v_r[c]), std::fabs(a.v_theta[c] - b.v_theta[c])),
                                  std::fabs(a.omega[c] - b.omega[c]) * R);
      d.v.Add(dv / speed_scale, where);
      const double dB = std::fmax(std::fmax(std::fabs(a.B_r[c] - b.B_r[c]), std::fabs(a.B_theta[c] - b.B_theta[c])),
                                  std::fabs(a.beta[c] - b.beta[c]) * R);
      if (q.B_r != 0.0)
        d.B.Add(dB / std::fabs(q.B_r), where);
      else
        d.B.Add(dB == 0.0 ? 0.0 : std::numeric_limits<double>::infinity(), where);
    }
  }
  return d;
}

// |residual| / scale of a ledger line; an exactly zero residual on a zero
// scale counts as zero, a nonzero one as infinite.
inline double Closure(const MeridianLedgerLine& l) {
  if (l.scale > 0.0) return std::fabs(l.residual) / l.scale;
  return l.residual == 0.0 ? 0.0 : std::numeric_limits<double>::infinity();
}

}  // namespace AMPS::MHD::TestSupport
