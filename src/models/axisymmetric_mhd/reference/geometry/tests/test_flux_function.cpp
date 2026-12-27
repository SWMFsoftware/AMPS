// test_flux_function.cpp -- face fluxes of poloidal fields against the flux
// function (Stokes theorem), proposal v3 Section 5 and Section 11 row
// "Flux-function B": "Face B.n dA equals corner Psi differences / max
// relative error <= 1e-13 of face scale".
//
// Convention under test (stated in the README):
//   Psi(R, z) = magnetic flux through the disc of radius R at height z,
//               counted positive along +z;
//   F_r     = integral of B_r     dA over a radial  face (normal +r_hat)
//           = Psi(r, theta_plus) - Psi(r, theta_minus);
//   F_theta = integral of B_theta dA over an angular face (normal +theta_hat)
//           = -(Psi(r_plus, theta) - Psi(r_minus, theta)).
// The left sides are adaptive quadratures of the field; the right sides are
// differences of Psi at the face corners.  Nothing is shared between the two
// except the definition of the field.
//
// "Face scale" is L1 = integral of |B.n| dA over the face (returned by the
// quadrature).  The corner differences carry the rounding of the corner
// values, 2 epsilon (|Psi_a| + |Psi_b|), which is allowed for separately.

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "amps_mhd_reference/ring_fields.hpp"
#include "amps_mhd_reference/ring_integrals.hpp"
#include "amps_mhd_reference/ring_measures.hpp"
#include "geometry_test_support.hpp"
#include "ring_closed_forms.hpp"

namespace ref = AMPS::MHD::Reference;
namespace gt = amhd_geometry_test;

namespace {

/// Section 11 gate on |quadrature - corner difference| / face scale.
constexpr long double kFaceGate = 1.0e-13L;
constexpr long double kEps = 1.0842021724855044340e-19L;  // 2^-63

/// Mesh faces r[0..nr], t[0..nt] (binary64, as a library would hold them).
struct Mesh {
  std::vector<double> r, t;
};

Mesh MakeMesh(double r_min, double r_max, int nr, int nt) {
  Mesh m;
  const double m_pi = static_cast<double>(ref::kSouthPoleColatitude);
  for (int i = 0; i <= nr; ++i) m.r.push_back(r_min + (r_max - r_min) * i / nr);
  for (int j = 0; j <= nt; ++j) m.t.push_back(m_pi * j / nt);
  m.t.back() = m_pi;  // the last face is the south pole exactly
  return m;
}

/// Outcome of the Stokes check of one field on one mesh.
struct StokesResult {
  long double worst_face = 0.0L;        ///< (mismatch beyond corner rounding) / face scale
  long double worst_divergence = 0.0L;  ///< |sum of the 4 face fluxes of a cell| / sum of face scales
  int faces = 0, loaded_faces = 0, unconverged = 0, unseen = 0;
  bool exact_zeros = true;  ///< faces with zero scale have exactly zero flux on both sides
};

/// Compares the quadrature of B.n with the corner differences of Psi on
/// every face of the mesh and closes the divergence on every cell.
/// `unseen_floor_Wb`: a face whose quadrature saw no field at all (L1 == 0)
/// may still have a corner difference up to this size (sampling limit of the
/// quadrature: a sliver of the support narrower than the node spacing).
StokesResult CheckStokes(const Mesh& mesh, const ref::PoloidalFieldFunction& B,
                         const ref::FluxFunction& psi, long double unseen_floor_Wb) {
  ref::QuadratureControl control;
  control.rel_tol = 0.0L;
  control.rel_tol_l1 = 2.0e-14L;
  control.initial_panels = 8;
  StokesResult out;
  const std::size_t nr = mesh.r.size() - 1, nt = mesh.t.size() - 1;
  std::vector<long double> flux_r((nr + 1) * nt), flux_t(nr * (nt + 1));
  std::vector<long double> scale_r((nr + 1) * nt), scale_t(nr * (nt + 1));  // face scales L1
  const auto judge = [&](const ref::QuadratureResult& q, long double from_psi, long double corners) {
    ++out.faces;
    if (!q.converged()) {
      ++out.unconverged;
      return;
    }
    const long double mismatch = std::fabs(q.value - from_psi);
    if (q.l1 == 0.0L) {
      // No node saw any field: the flux is exactly zero; the corner
      // difference must vanish too (up to the sampling floor).
      if (from_psi != 0.0L) ++out.unseen;
      if (q.value != 0.0L || mismatch > unseen_floor_Wb) out.exact_zeros = false;
      return;
    }
    ++out.loaded_faces;
    const long double beyond_rounding = std::fmax(mismatch - 2.0L * kEps * corners, 0.0L);
    out.worst_face = std::fmax(out.worst_face, beyond_rounding / q.l1);
  };
  for (std::size_t i = 0; i <= nr; ++i) {
    for (std::size_t j = 0; j < nt; ++j) {
      const ref::RadialFace face{mesh.r[i], mesh.t[j], mesh.t[j + 1]};
      const ref::QuadratureResult q = ref::IntegrateRadialFaceFlux(face, B, control);
      const long double a = ref::FluxFunctionAtCorner(psi, face.r, face.theta_minus);
      const long double b = ref::FluxFunctionAtCorner(psi, face.r, face.theta_plus);
      judge(q, b - a, std::fabs(a) + std::fabs(b));
      flux_r[i * nt + j] = q.estimate;
      scale_r[i * nt + j] = q.l1;
    }
  }
  for (std::size_t i = 0; i < nr; ++i) {
    for (std::size_t j = 0; j <= nt; ++j) {
      const ref::AngularFace face{mesh.t[j], mesh.r[i], mesh.r[i + 1]};
      const ref::QuadratureResult q = ref::IntegrateAngularFaceFlux(face, B, control);
      const long double a = ref::FluxFunctionAtCorner(psi, face.r_minus, face.theta);
      const long double b = ref::FluxFunctionAtCorner(psi, face.r_plus, face.theta);
      judge(q, -(b - a), std::fabs(a) + std::fabs(b));
      flux_t[i * (nt + 1) + j] = q.estimate;
      scale_t[i * (nt + 1) + j] = q.l1;
    }
  }
  // Discrete divergence of every cell from the quadratures alone.
  for (std::size_t i = 0; i < nr; ++i) {
    for (std::size_t j = 0; j < nt; ++j) {
      const long double fr_out = flux_r[(i + 1) * nt + j], fr_in = flux_r[i * nt + j];
      const long double ft_out = flux_t[i * (nt + 1) + j + 1], ft_in = flux_t[i * (nt + 1) + j];
      // Normalised by the face scales, not by the net fluxes: a face that
      // contains a whole loop cross-section has zero net flux and a finite
      // scale, and its quadrature returns rounding noise of that scale.
      const long double scale = scale_r[(i + 1) * nt + j] + scale_r[i * nt + j] +
                                scale_t[i * (nt + 1) + j + 1] + scale_t[i * (nt + 1) + j];
      if (scale > 0.0L) {
        out.worst_divergence =
            std::fmax(out.worst_divergence, std::fabs((fr_out - fr_in) + (ft_out - ft_in)) / scale);
      }
    }
  }
  return out;
}

void Report(const std::string& name, const StokesResult& s, const char* metric) {
  gt::Check(s.unconverged == 0, name + ": every face quadrature converged",
            std::to_string(s.faces) + " faces, " + std::to_string(s.loaded_faces) + " carry flux, " +
                std::to_string(s.unseen) + " below the sampling floor");
  gt::CheckLE(name + ": |face quadrature - corner Psi difference| / face scale", s.worst_face, kFaceGate, metric);
  gt::Check(s.exact_zeros, name + ": faces outside the field have exactly zero flux");
  gt::CheckLE(name + ": discrete divergence of the quadratures / summed face scales", s.worst_divergence, kFaceGate,
              "cell divergence closure of quadrature fluxes / summed face scales");
}

// ---------------------------------------------------------------------------
// (a) Uniform axial field
// ---------------------------------------------------------------------------
void TestUniformAxialField() {
  const long double Bz = 3.0e-5L;  // [T]
  const ref::PoloidalFieldFunction B = [Bz](const ref::MeridianPoint& p) { return ref::UniformAxialField(Bz, p); };
  const ref::FluxFunction psi = [Bz](long double R, long double z) { return ref::UniformAxialPsi(Bz, R, z); };

  // Pointwise: components against the definition written out here, and the
  // two argument forms against each other.
  {
    gt::Random rng(11u);
    long double worst = 0.0L;
    for (int i = 0; i < 1000; ++i) {
      const long double r = rng.LogUniform(0.1L, 1.0e11L), theta = rng.Uniform(0.0L, 3.14159L);
      const ref::PoloidalField b = ref::UniformAxialField(Bz, r, theta);
      const ref::PoloidalField c = ref::UniformAxialField(Bz, ref::MakeMeridianPoint(r, theta));
      worst = std::fmax(worst, std::fabs(b.B_r - Bz * std::cos(theta)) / Bz);
      worst = std::fmax(worst, std::fabs(b.B_theta + Bz * std::sin(theta)) / Bz);
      worst = std::fmax(worst, (std::fabs(b.B_r - c.B_r) + std::fabs(b.B_theta - c.B_theta)) / Bz);
    }
    gt::CheckLE("uniform field: B_r = Bz cos(theta), B_theta = -Bz sin(theta) at 1000 points", worst, 4.0e-19L);
    gt::CheckLE("uniform field: Psi = pi R^2 Bz", gt::RelErr(ref::UniformAxialPsi(Bz, 3.0L, -7.0L),
                                                           gt::TestPi() * 9.0L * Bz), 4.0e-19L);
  }

  // Sign and orientation, in numbers.  Bz > 0:
  //  * northern polar cap, outward normal: flux = +Psi(r, theta_plus) > 0;
  //  * southern polar cap, outward normal: field enters, flux < 0;
  //  * conical face in the northern hemisphere, normal +theta_hat (pointing
  //    away from the +z axis and downwards): B_theta = -Bz sin(theta) < 0.
  {
    ref::QuadratureControl control;
    control.rel_tol = 1.0e-16L;
    const double m_pi = static_cast<double>(ref::kSouthPoleColatitude);
    const long double north = ref::IntegrateRadialFaceFlux({2.0L, 0.0L, 0.5L}, B, control).value;
    const long double south = ref::IntegrateRadialFaceFlux({2.0L, 2.6L, m_pi}, B, control).value;
    const long double cone = ref::IntegrateAngularFaceFlux({0.7L, 1.0L, 2.0L}, B, control).value;
    const long double R_n = 2.0L * std::sin(0.5L), R_s = 2.0L * std::sin(gt::TestSupplement(2.6L));
    const long double pi = gt::TestPi();
    gt::Check(north > 0.0L && south < 0.0L && cone < 0.0L,
              "orientation: +z field leaves through the northern cap (+), enters through the southern cap (-), "
              "and crosses a northern cone against +theta_hat (-)",
              "F = " + gt::Sci(north) + ", " + gt::Sci(south) + ", " + gt::Sci(cone) + " Wb");
    gt::CheckLE("northern cap: F_r = +pi R^2 Bz", gt::RelErr(north, pi * R_n * R_n * Bz), 1.0e-15L);
    gt::CheckLE("southern cap: F_r = -pi R^2 Bz", gt::RelErr(south, -pi * R_s * R_s * Bz), 1.0e-15L);
    gt::CheckLE("northern cone theta = 0.7: F_theta = -pi (R_plus^2 - R_minus^2) Bz",
                gt::RelErr(cone, -pi * 3.0L * std::sin(0.7L) * std::sin(0.7L) * Bz), 1.0e-15L);
    // The helpers that encode the convention give the same numbers ...
    gt::CheckLE("RadialFaceFluxFromPsi agrees with the quadrature (northern cap)",
                gt::RelErr(ref::RadialFaceFluxFromPsi(psi, {2.0L, 0.0L, 0.5L}), north), 1.0e-15L);
    gt::CheckLE("AngularFaceFluxFromPsi agrees with the quadrature (northern cone)",
                gt::RelErr(ref::AngularFaceFluxFromPsi(psi, {0.7L, 1.0L, 2.0L}), cone), 1.0e-15L);
    // ... and the opposite sign convention is off by 200 %.
    gt::Check(gt::RelErr(-ref::AngularFaceFluxFromPsi(psi, {0.7L, 1.0L, 2.0L}), cone) > 1.9L,
              "the opposite sign for F_theta (+Delta_r Psi) contradicts the quadrature by a factor -1");
  }

  Report("uniform axial field, shell 1..2 m, 8 x 16 cells incl. polar caps",
         CheckStokes(MakeMesh(1.0, 2.0, 8, 16), B, psi, 0.0L),
         "uniform axial field: |face quadrature - corner Psi difference| / face scale");
  Report("uniform axial field, shell 1.7e9..3.5e10 m, 6 x 33 cells incl. polar caps",
         CheckStokes(MakeMesh(1.7e9, 3.5e10, 6, 33), B, psi, 0.0L),
         "uniform axial field: |face quadrature - corner Psi difference| / face scale");
}

// ---------------------------------------------------------------------------
// (b) Compact smooth loops
// ---------------------------------------------------------------------------
void TestCompactLoops() {
  const Mesh mesh = MakeMesh(1.0, 2.0, 8, 16);
  struct Named {
    const char* name;
    ref::CompactFluxLoop loop;
  };
  const ref::CompactFluxLoop on_axis{2.0e3L, 0.0L, -1.5L, 0.45L, 4};
  const ref::CompactFluxLoop overlapping{1.5e3L, 0.2L, 1.35L, 0.45L, 4};
  const Named cases[] = {
      {"(i) loop off the axis, centre (R, z) = (1.3, 0.5), a = 0.3", {1.0e3L, 1.3L, 0.5L, 0.3L, 4}},
      {"(i) loop off the axis in the south, centre (1.1, -1.0), a = 0.35, exponent 6", {1.0e3L, 1.1L, -1.0L, 0.35L, 6}},
      {"(ii) loop centred on the axis, centre (0, -1.5), a = 0.45", on_axis},
      {"(ii) loop centred on the axis in the north, centre (0, 1.5), a = 0.45", {2.0e3L, 0.0L, 1.5L, 0.45L, 4}},
      {"(iii) axis loop translated by v_z t = +0.25 m/s * 0.37 s", ref::TranslateLoop(on_axis, 0.25L, 0.37L)},
      {"(iii) axis loop translated by v_z t = +0.25 m/s * 12.2 s (to the northern cap)",
       ref::TranslateLoop(on_axis, 0.25L, 12.2L)},
      {"(iii) loop overlapping the axis, centre (0.2, 1.35)", overlapping},
      {"(iii) loop overlapping the axis translated by v_z t = -0.5 m/s * 5.5 s",
       ref::TranslateLoop(overlapping, -0.5L, 5.5L)},
  };
  for (const Named& n : cases) {
    const ref::CompactFluxLoop loop = n.loop;
    const ref::PoloidalFieldFunction B = [loop](const ref::MeridianPoint& p) { return ref::CompactLoopField(loop, p); };
    const ref::FluxFunction psi = [loop](long double R, long double z) { return ref::CompactLoopPsi(loop, R, z); };
    // Sampling floor: a sliver of the support narrower than the node spacing
    // of the initial panels (1/(2*8*12) of a face) carries less than this.
    Report(n.name, CheckStokes(mesh, B, psi, 1.0e-16L * loop.amplitude_Wb),
           "compact loops: |face quadrature - corner Psi difference| / face scale");
  }
  gt::Check(ref::TranslateLoop(on_axis, 0.25L, 0.37L).z0_m == -1.5L + 0.25L * 0.37L &&
                ref::TranslateLoop(on_axis, 0.25L, 0.37L).R0_m == 0.0L,
            "TranslateLoop moves the centre by v_z t along z and nothing else");

  // The field of the loop against its own flux function, by two routes:
  // analytic gradient -> B, and numerical (Richardson) derivatives -> B.
  {
    const ref::CompactFluxLoop loop = cases[0].loop;
    const ref::FluxFunction psi = [loop](long double R, long double z) { return ref::CompactLoopPsi(loop, R, z); };
    const long double scale = loop.amplitude_Wb / (gt::TestPi() * loop.radius_m * loop.radius_m);  // [T]
    gt::Random rng(77u);
    long double worst_gradient = 0.0L, worst_numerical = 0.0L, worst_estimate_ratio = 0.0L;
    for (int i = 0; i < 300; ++i) {
      // Points inside the support, away from its edge (the numerical
      // derivative needs a smooth neighbourhood of its stencil).
      const long double rho = 0.8L * std::sqrt(rng.Uniform()), angle = rng.Uniform(0.0L, 6.2831853L);
      const long double R = loop.R0_m + loop.radius_m * rho * std::cos(angle);
      const long double z = loop.z0_m + loop.radius_m * rho * std::sin(angle);
      const ref::MeridianPoint p = ref::MakeMeridianPoint(std::hypot(R, z), std::atan2(R, z));
      const ref::PoloidalField direct = ref::CompactLoopField(loop, p);
      const ref::PoloidalField from_gradient =
          ref::PoloidalFieldFromCylindricalGradient(p, ref::CompactLoopGradient(loop, p.R, p.z));
      worst_gradient = std::fmax(worst_gradient, (std::fabs(direct.B_r - from_gradient.B_r) +
                                                  std::fabs(direct.B_theta - from_gradient.B_theta)) / scale);
      const ref::PoloidalFieldEstimate numerical = ref::PoloidalFieldFromPsiNumerical(psi, p, 0.02L);
      const long double err_r = std::fabs(numerical.B_r.value - direct.B_r);
      const long double err_t = std::fabs(numerical.B_theta.value - direct.B_theta);
      worst_numerical = std::fmax(worst_numerical, (err_r + err_t) / scale);
      worst_estimate_ratio = std::fmax(worst_estimate_ratio,
                                       std::fmax(err_r / numerical.B_r.abs_error, err_t / numerical.B_theta.abs_error));
    }
    gt::CheckLE("compact loop: B from the analytic gradient of Psi equals CompactLoopField (300 points) / field scale",
                worst_gradient, 1.0e-16L, "compact loop: B from gradient of Psi vs closed-form B / field scale");
    gt::CheckLE("compact loop: B from numerical derivatives of Psi equals CompactLoopField (300 points) / field scale",
                worst_numerical, 1.0e-13L, "B from numerical derivatives of Psi vs closed-form B / field scale");
    // The reported estimate assumes that Psi itself is evaluated to a few
    // epsilon.  The loop's Psi contains q = 1 - rho^2 formed by subtraction
    // and raised to the 4th power (about 10 epsilon at q = 0.4), so the
    // estimate may be exceeded by a small factor at the rounding floor.
    gt::CheckLE("numerical derivatives: actual error / reported estimate (rounding floor, see comment)",
                worst_estimate_ratio, 4.0L, "numerical derivatives of the loop Psi: actual error / reported estimate");
    // On the axis the loop field is regular: B_z = A q^m/(pi a^2), B_R = 0.
    const ref::CompactFluxLoop axis_loop = on_axis;
    const ref::PoloidalField b = ref::CompactLoopField(axis_loop, ref::MakeMeridianPoint(1.4L, ref::kSouthPoleColatitude));
    const long double q = 1.0L - 0.1L * 0.1L / (0.45L * 0.45L);  // centre z = -1.5, point z = -1.4
    const long double Bz_expected = axis_loop.amplitude_Wb * q * q * q * q / (gt::TestPi() * 0.45L * 0.45L);
    // At the south pole r_hat = -z_hat: B_r = -B_z.
    gt::CheckLE("compact loop on the axis: B_r = -B_z = -A q^m/(pi a^2) at the south pole, B_theta = 0",
                std::fabs(b.B_r + Bz_expected) / Bz_expected + std::fabs(b.B_theta) / Bz_expected, 1.0e-17L);
  }
}

// ---------------------------------------------------------------------------
// General smooth flux function with numerical derivatives; the helpers
// ---------------------------------------------------------------------------
void TestGeneralFluxFunction() {
  // Dipole flux function Psi = A R^2 / r^3 (smooth for r > 0), field from
  // numerical derivatives of Psi only.
  const long double A = 5.0e2L;
  const ref::FluxFunction psi = [A](long double R, long double z) {
    const long double r2 = R * R + z * z;
    return A * R * R / (r2 * std::sqrt(r2));
  };
  const ref::PoloidalFieldFunction B = [&psi](const ref::MeridianPoint& p) {
    const ref::PoloidalFieldEstimate e = ref::PoloidalFieldFromPsiNumerical(psi, p, 0.05L * p.r);
    return ref::PoloidalField{e.B_r.value, e.B_theta.value};
  };
  // Pointwise against the dipole in closed form: B_r = 2 A cos(theta)/(2 pi r^3) ...
  // from B_r = dPsi/dtheta / (2 pi r^2 sin) with Psi = A sin^2(theta)/r,
  // B_theta = -dPsi/dr / (2 pi r sin) = A sin(theta)/(2 pi r^3).
  {
    gt::Random rng(5u);
    long double worst = 0.0L;
    for (int i = 0; i < 200; ++i) {
      const long double r = rng.Uniform(1.0L, 2.0L), theta = rng.Uniform(0.05L, 3.09L);
      const ref::MeridianPoint p = ref::MakeMeridianPoint(r, theta);
      const ref::PoloidalField b = B(p);
      const long double scale = A / (ref::kTwoPi * r * r * r);
      worst = std::fmax(worst, std::fabs(b.B_r - 2.0L * scale * p.cos_theta) / scale);
      worst = std::fmax(worst, std::fabs(b.B_theta - scale * p.sin_theta) / scale);
      const ref::PoloidalField s = ref::PoloidalFieldFromSphericalGradient(
          p, -A * p.sin_theta * p.sin_theta / (r * r), 2.0L * A * p.sin_theta * p.cos_theta / r);
      worst = std::fmax(worst, (std::fabs(s.B_r - 2.0L * scale * p.cos_theta) +
                                std::fabs(s.B_theta - scale * p.sin_theta)) / scale);
    }
    gt::CheckLE("dipole: B from numerical and from spherical derivatives of Psi vs closed form (200 points)", worst,
                1.0e-13L, "B from numerical derivatives of Psi vs closed-form B / field scale");
  }
  // Stokes on a mesh without the axis rows (the numerical derivative is not
  // defined on the axis), at the accuracy of the numerical field.
  {
    ref::QuadratureControl control;
    control.rel_tol = 1.0e-12L;
    long double worst = 0.0L;
    bool converged = true;
    for (int i = 0; i <= 3; ++i) {
      for (int j = 0; j < 6; ++j) {
        const ref::RadialFace face{1.0L + i / 3.0L, 0.3L + 0.4L * j, 0.3L + 0.4L * (j + 1)};
        const ref::QuadratureResult q = ref::IntegrateRadialFaceFlux(face, B, control);
        converged = converged && q.converged();
        worst = std::fmax(worst, std::fabs(q.estimate - ref::RadialFaceFluxFromPsi(psi, face)) / q.l1);
      }
    }
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j <= 6; ++j) {
        const ref::AngularFace face{0.3L + 0.4L * j, 1.0L + i / 3.0L, 1.0L + (i + 1) / 3.0L};
        const ref::QuadratureResult q = ref::IntegrateAngularFaceFlux(face, B, control);
        converged = converged && q.converged();
        worst = std::fmax(worst, std::fabs(q.estimate - ref::AngularFaceFluxFromPsi(psi, face)) / q.l1);
      }
    }
    gt::Check(converged, "dipole with numerically differentiated B: 45 face quadratures converged");
    gt::CheckLE("dipole with numerically differentiated B: |face quadrature - corner Psi difference| / face scale",
                worst, 1.0e-11L, "numerically differentiated B: |face quadrature - corner Psi difference| / face scale");
  }
  // Richardson differentiation on its own.
  {
    const ref::Estimate d = ref::DifferentiateRichardson([](long double x) { return std::sin(3.0L * x); }, 0.4L, 0.1L);
    const long double exact = 3.0L * std::cos(1.2L);
    gt::CheckLE("DifferentiateRichardson: d/dx sin(3x) at 0.4", gt::RelErr(d.value, exact), 1.0e-15L);
    gt::Check(std::fabs(d.value - exact) <= d.abs_error + 2.2e-19L * std::fabs(exact),
              "DifferentiateRichardson: error estimate bounds the actual error",
              "actual " + gt::Sci(std::fabs(d.value - exact)) + ", estimate " + gt::Sci(d.abs_error));
  }
  // Refusals.
  const ref::ErrorKind bad = ref::ErrorKind::kInvalidInput;
  const ref::MeridianPoint pole = ref::MakeMeridianPoint(1.0L, 0.0L);
  GEOM_EXPECT_THROW(ref::PoloidalFieldFromCylindricalGradient(pole, ref::FluxGradient{1.0L, 1.0L}), bad,
                    "B from the gradient of Psi on the axis refused (division by R)");
  GEOM_EXPECT_THROW(ref::PoloidalFieldFromSphericalGradient(pole, 1.0L, 1.0L), bad,
                    "B from spherical derivatives of Psi on the axis refused");
  GEOM_EXPECT_THROW(ref::PoloidalFieldFromPsiNumerical(psi, pole, 0.01L), bad,
                    "numerical B on the axis refused");
  GEOM_EXPECT_THROW(ref::CompactLoopPsi(ref::CompactFluxLoop{1.0L, 1.0L, 0.0L, 0.0L, 4}, 1.0L, 0.0L), bad,
                    "compact loop of zero radius refused");
  GEOM_EXPECT_THROW(ref::CompactLoopPsi(ref::CompactFluxLoop{1.0L, 1.0L, 0.0L, 0.5L, 1}, 1.0L, 0.0L), bad,
                    "compact loop with exponent 1 (discontinuous B) refused");
  GEOM_EXPECT_THROW(ref::IntegrateRadialFaceFlux({1.0L, 0.1L, 0.2L}, ref::PoloidalFieldFunction()), bad,
                    "empty field function refused");
  GEOM_EXPECT_THROW(ref::DifferentiateRichardson([](long double x) { return x; }, 0.0L, 0.0L), bad,
                    "numerical derivative with step 0 refused");
}

}  // namespace

int main() {
  TestUniformAxialField();
  TestCompactLoops();
  TestGeneralFluxFunction();
  return gt::Finish("geometry.flux_function");
}
