// test_jump.cpp -- the states on the two sides of the manufactured front
// satisfy the ideal-MHD jump conditions.
//
// For many (theta, t) the test takes states 1 and 2 as the package returns
// them, in (r, theta) components, and checks
//   1. the seven planar residuals [F - V_s U] of ComputeJumpResiduals after
//      projecting both states on the returned normal n and tangent
//      t = (-n_theta, n_r)                                   (<= 1e-12 of scale),
//   2. the same conservation laws in a second, coordinate-free form written
//      here (components along e_r and e_theta, not along n and t)  (<= 1e-12),
//   3. the continuity of the normal field                     (to rounding),
//   4. the admissibility flags of the fast shock and 1 < rho2/rho1 < 4,
//   5. the derived front quantities (u1, compression, theta_Bn, entropy
//      jump, fast and Alfven speeds) against formulas written here,
//   6. state 1 against a wind formula written here, and state 3.

#include <cmath>
#include <cstdio>
#include <string>

#include "amps_mhd_reference/planar_jump.hpp"
#include "amps_mhd_reference_manufactured/surfaces.hpp"
#include "manufactured_test_support.hpp"

namespace {

using namespace AMPS::MHD::Reference;
using namespace AMPS::MHD::Reference::Manufactured;
namespace mt = amhd_manufactured_test;
using LD = long double;

// Gate of the jump residuals: fraction of the larger flux operand.
constexpr LD kJumpGate = 1.0e-12L;
// "To rounding" for a quantity formed from a few double-rounded numbers.
constexpr LD kRoundingGate = 1.0e-15L;

// The wind written independently of the package (powers of x = r/r0).
struct TestWind {
  LD rho, p, Br, vr;
};
TestWind WindAt(const Parameters& p, LD r) {
  const LD r0 = static_cast<LD>(p.r0_Rsun) * p.R_sun_m;
  const LD p0 = static_cast<LD>(p.rho0_kg_m3) * p.GM_m3_s2 / (3.0L * r0);
  const LD B0 = std::sqrt(static_cast<LD>(p.mu0_H_m) * p.rho0_kg_m3) * p.vA0_m_s;
  const LD x = r / r0;
  return {p.rho0_kg_m3 / (x * x), p0 / (x * x * x), B0 / (x * x), p.u0_m_s};
}

// A state in (r, theta) components, long double.
struct Vec {
  LD r, th;
};
struct StateRT {
  LD rho, p;
  Vec v, B;
};
StateRT FromPrimitive(const Primitive& q) {
  return {q[kRho], q[kPressure], {q[kVr], q[kVtheta]}, {q[kBr], q[kBtheta]}};
}
LD Dot(const Vec& a, const Vec& b) { return a.r * b.r + a.th * b.th; }

// Lab-frame flux through a surface with unit normal n and conserved
// densities, coordinate free (no tangent vector needed):
//   mass       F = rho v_n                                   U = rho
//   momentum   F = rho v v_n + (p + B^2/2mu0) n - B_n B/mu0  U = rho v
//   induction  F = B v_n - B_n v                             U = B
//   energy     F = (E + p + B^2/2mu0) v_n - B_n (v.B)/mu0    U = E
//   E = p/(gamma-1) + rho v^2/2 + B^2/2mu0.
// Order: mass, momentum r, momentum theta, induction r, induction theta, energy.
constexpr int kVectorCount = 6;
const char* const kVectorName[kVectorCount] = {"mass",        "momentum_r",      "momentum_theta",
                                               "induction_r", "induction_theta", "energy"};
void FluxAndDensity(const StateRT& s, const Vec& n, LD gamma, LD mu0, LD* F, LD* U) {
  const LD vn = Dot(s.v, n), Bn = Dot(s.B, n);
  const LD v2 = Dot(s.v, s.v), B2 = Dot(s.B, s.B);
  const LD ptot = s.p + B2 / (2.0L * mu0);
  const LD E = s.p / (gamma - 1.0L) + 0.5L * s.rho * v2 + B2 / (2.0L * mu0);
  F[0] = s.rho * vn;
  U[0] = s.rho;
  F[1] = s.rho * s.v.r * vn + ptot * n.r - Bn * s.B.r / mu0;
  U[1] = s.rho * s.v.r;
  F[2] = s.rho * s.v.th * vn + ptot * n.th - Bn * s.B.th / mu0;
  U[2] = s.rho * s.v.th;
  F[3] = s.B.r * vn - Bn * s.v.r;
  U[3] = s.B.r;
  F[4] = s.B.th * vn - Bn * s.v.th;
  U[4] = s.B.th;
  F[5] = (E + ptot) * vn - Bn * Dot(s.v, s.B) / mu0;
  U[5] = E;
}

// Fast speed along the normal, written independently:
//   c_f^2 = [a^2 + vA^2 + sqrt((a^2 + vA^2)^2 - 4 a^2 vAn^2)]/2.
LD FastSpeed(const StateRT& s, LD Bn, LD gamma, LD mu0) {
  const LD a2 = gamma * s.p / s.rho;
  const LD vA2 = Dot(s.B, s.B) / (mu0 * s.rho);
  const LD vAn2 = Bn * Bn / (mu0 * s.rho);
  return std::sqrt(0.5L * (a2 + vA2 + std::sqrt((a2 + vA2) * (a2 + vA2) - 4.0L * a2 * vAn2)));
}

// Worst values over a set of front points.
struct Worst {
  LD planar[kJumpComponentCount] = {};
  LD solver = 0.0L;
  LD vector[kVectorCount] = {};
  LD bn_jump = 0.0L;
  LD wind = 0.0L;
  LD u1 = 0.0L, u2 = 0.0L, compression = 0.0L, mass_flux = 0.0L, cos_theta_bn = 0.0L;
  LD entropy = 0.0L, cf1 = 0.0L, cf2 = 0.0L, van1 = 0.0L, van2 = 0.0L;
  LD unit_normal = 0.0L, ejecta = 0.0L;
  LD min_compression = 1.0e300L, max_compression = 0.0L;
  LD min_mach = 1.0e300L, max_mach = 0.0L;
  LD min_entropy = 1.0e300L;
  long points = 0, admissible = 0, compression_in_range = 0, zero_phi = 0, tags_ok = 0;
  long single_root = 0;
};

void Keep(LD* worst, LD value) {
  if (!(value <= *worst)) *worst = value;
}

void Accumulate(const Parameters& p, double theta_prime, double time_s, Worst* w) {
  const FrontData fd = ComputeFrontData(p, theta_prime, time_s);
  const LD gamma = p.gamma, mu0 = p.mu0_H_m;
  const StateRT s1 = FromPrimitive(fd.upstream), s2 = FromPrimitive(fd.downstream);
  const Vec n{fd.normal_r, fd.normal_theta};
  const Vec tangent{-n.th, n.r};  // t = (-n_theta, n_r)
  const LD Vs = fd.normal_speed_m_s;
  ++w->points;

  // 1. planar residuals of the qualified jump roots.
  PlanarPrimitiveSI up, down;
  up.rho_kg_m3 = fd.upstream[kRho];
  up.p_Pa = fd.upstream[kPressure];
  up.v_m_s = {static_cast<double>(Dot(s1.v, n)), static_cast<double>(Dot(s1.v, tangent)),
              fd.upstream[kVphi]};
  up.Bt_T = {static_cast<double>(Dot(s1.B, tangent)), fd.upstream[kBphi]};
  down.rho_kg_m3 = fd.downstream[kRho];
  down.p_Pa = fd.downstream[kPressure];
  down.v_m_s = {static_cast<double>(Dot(s2.v, n)), static_cast<double>(Dot(s2.v, tangent)),
                fd.downstream[kVphi]};
  down.Bt_T = {static_cast<double>(Dot(s2.B, tangent)), fd.downstream[kBphi]};
  const LD Bn1 = Dot(s1.B, n), Bn2 = Dot(s2.B, n);
  const JumpResiduals res = ComputeJumpResiduals(up, down, static_cast<double>(Bn1),
                                                 fd.normal_speed_m_s, p.gamma, p.mu0_H_m);
  for (std::size_t k = 0; k < kJumpComponentCount; ++k) Keep(&w->planar[k], res.normalized[k]);
  Keep(&w->solver, fd.residuals.max_normalized);

  // 2. coordinate-free residuals (F2 - F1) - V_s (U2 - U1).
  LD F1[kVectorCount], U1[kVectorCount], F2[kVectorCount], U2[kVectorCount];
  FluxAndDensity(s1, n, gamma, mu0, F1, U1);
  FluxAndDensity(s2, n, gamma, mu0, F2, U2);
  for (int k = 0; k < kVectorCount; ++k) {
    const LD residual = std::fabs((F2[k] - F1[k]) - Vs * (U2[k] - U1[k]));
    LD scale = std::fabs(F1[k]);
    scale = std::fmax(scale, std::fabs(F2[k]));
    scale = std::fmax(scale, std::fabs(Vs * U1[k]));
    scale = std::fmax(scale, std::fabs(Vs * U2[k]));
    if (scale > 0.0L) Keep(&w->vector[k], residual / scale);
    else if (residual != 0.0L) Keep(&w->vector[k], HUGE_VALL);
  }

  // 3. normal field.
  Keep(&w->bn_jump, std::fabs(Bn2 - Bn1) / std::sqrt(Dot(s1.B, s1.B)));
  Keep(&w->unit_normal, std::fabs(Dot(n, n) - 1.0L));

  // 4. admissibility.
  if (fd.admissible_fast_shock && fd.shock.IsAdmissibleFastShock() && fd.shock.entropy_increases &&
      fd.shock.upstream_superfast && fd.shock.downstream_subfast &&
      fd.shock.downstream_superalfvenic && fd.shock.compression_within_limit) {
    ++w->admissible;
  }
  if (fd.compression > 1.0 && fd.compression < 4.0) ++w->compression_in_range;
  if (fd.shock.scan_roots == 1) ++w->single_root;
  if (fd.compression < w->min_compression) w->min_compression = fd.compression;
  if (fd.compression > w->max_compression) w->max_compression = fd.compression;

  // 5. derived quantities.
  const LD u1 = Vs - Dot(s1.v, n), u2 = Vs - Dot(s2.v, n);
  Keep(&w->u1, mt::RelErr(fd.u1_m_s, u1));
  Keep(&w->u2, mt::RelErr(fd.u2_m_s, u2));
  Keep(&w->compression, mt::RelErr(fd.compression, s2.rho / s1.rho));
  Keep(&w->mass_flux, mt::RelErr(s2.rho * u2, s1.rho * u1));
  Keep(&w->cos_theta_bn, std::fabs(std::cos(static_cast<LD>(fd.theta_Bn_rad)) -
                                   std::fabs(Bn1) / std::sqrt(Dot(s1.B, s1.B))));
  Keep(&w->entropy,
       mt::RelErr(fd.entropy_jump, std::log(s2.p / s1.p) - gamma * std::log(s2.rho / s1.rho)));
  const LD cf1 = FastSpeed(s1, Bn1, gamma, mu0), cf2 = FastSpeed(s2, Bn1, gamma, mu0);
  Keep(&w->cf1, mt::RelErr(fd.fast_speed_upstream_m_s, cf1));
  Keep(&w->cf2, mt::RelErr(fd.fast_speed_downstream_m_s, cf2));
  Keep(&w->van1, mt::RelErr(fd.normal_alfven_speed_upstream_m_s,
                            std::fabs(Bn1) / std::sqrt(mu0 * s1.rho)));
  Keep(&w->van2, mt::RelErr(fd.normal_alfven_speed_downstream_m_s,
                            std::fabs(Bn1) / std::sqrt(mu0 * s2.rho)));
  if (u1 / cf1 < w->min_mach) w->min_mach = u1 / cf1;
  if (u1 / cf1 > w->max_mach) w->max_mach = u1 / cf1;
  if (fd.entropy_jump < w->min_entropy) w->min_entropy = fd.entropy_jump;

  // 6. state 1 is the wind at the front point; state 3; exact zeros; tags.
  const TestWind wind = WindAt(p, fd.radius_m);
  Keep(&w->wind, mt::RelErr(fd.upstream[kRho], wind.rho));
  Keep(&w->wind, mt::RelErr(fd.upstream[kPressure], wind.p));
  Keep(&w->wind, mt::RelErr(fd.upstream[kBr], wind.Br));
  Keep(&w->wind, mt::RelErr(fd.upstream[kVr], wind.vr));
  Keep(&w->ejecta, mt::RelErr(fd.ejecta[kRho], static_cast<LD>(p.D) * fd.downstream[kRho]));
  bool same = true;
  for (std::size_t k : {kPressure, kVr, kVtheta, kVphi, kBr, kBtheta, kBphi}) {
    same = same && fd.ejecta[k] == fd.downstream[k];
  }
  if (!same) Keep(&w->ejecta, HUGE_VALL);
  if (fd.upstream[kVphi] == 0.0 && fd.upstream[kBphi] == 0.0 && fd.downstream[kVphi] == 0.0 &&
      fd.downstream[kBphi] == 0.0 && fd.ejecta[kVphi] == 0.0 && fd.ejecta[kBphi] == 0.0 &&
      fd.upstream[kVtheta] == 0.0 && fd.upstream[kBtheta] == 0.0) {
    ++w->zero_phi;
  }
  if (fd.upstream[kTag] == 0.0 && fd.downstream[kTag] == 0.0 && fd.ejecta[kTag] == 1.0) {
    ++w->tags_ok;
  }
}

void Report(const std::string& label, const Worst& w) {
  static const char* const kPlanarName[kJumpComponentCount] = {
      "mass", "momentum_n", "momentum_t", "momentum_phi", "induction_t", "induction_phi", "energy"};
  mt::Info(mt::Text("%s: %ld front points, compression %.6Lf .. %.6Lf, fast Mach number "
                    "u1/c_f1 %.4Lf .. %.4Lf, smallest entropy jump %.4Lf",
                    label.c_str(), w.points, w.min_compression, w.max_compression, w.min_mach,
                    w.max_mach, w.min_entropy));
  for (std::size_t k = 0; k < kJumpComponentCount; ++k) {
    mt::CheckLE(label + ".planar_residual." + kPlanarName[k], w.planar[k], kJumpGate,
                "planar jump residual / scale");
  }
  mt::CheckLE(label + ".solver_reported_residual", w.solver, kJumpGate,
              "planar jump residual / scale");
  for (int k = 0; k < kVectorCount; ++k) {
    mt::CheckLE(label + ".vector_residual." + kVectorName[k], w.vector[k], kJumpGate,
                "coordinate-free jump residual / scale");
  }
  mt::CheckLE(label + ".normal_field_jump_over_B", w.bn_jump, kRoundingGate,
              "|B2.n - B1.n| / |B1|");
  mt::CheckLE(label + ".unit_normal", w.unit_normal, kRoundingGate, "| |n|^2 - 1 |");
  mt::Check(w.admissible == w.points, label + ".admissible_fast_shock",
            mt::Text("%ld of %ld", w.admissible, w.points));
  mt::Check(w.compression_in_range == w.points, label + ".compression_between_1_and_4",
            mt::Text("%ld of %ld", w.compression_in_range, w.points));
  mt::Check(w.single_root == w.points, label + ".single_root_in_bracket",
            mt::Text("%ld of %ld", w.single_root, w.points));
  mt::CheckLE(label + ".u1", w.u1, 1.0e-13L, "derived front quantities (relative)");
  mt::CheckLE(label + ".u2", w.u2, 1.0e-13L, "derived front quantities (relative)");
  mt::CheckLE(label + ".compression", w.compression, 1.0e-13L,
              "derived front quantities (relative)");
  mt::CheckLE(label + ".mass_flux_rho_u", w.mass_flux, 1.0e-12L,
              "derived front quantities (relative)");
  mt::CheckLE(label + ".cos_theta_Bn", w.cos_theta_bn, kRoundingGate, "| cos(theta_Bn) - |Bn|/|B| |");
  mt::CheckLE(label + ".entropy_jump", w.entropy, 1.0e-13L,
              "derived front quantities (relative)");
  mt::CheckLE(label + ".fast_speed_upstream", w.cf1, 1.0e-13L,
              "derived front quantities (relative)");
  mt::CheckLE(label + ".fast_speed_downstream", w.cf2, 1.0e-13L,
              "derived front quantities (relative)");
  mt::CheckLE(label + ".normal_alfven_speed_upstream", w.van1, 1.0e-13L,
              "derived front quantities (relative)");
  mt::CheckLE(label + ".normal_alfven_speed_downstream", w.van2, 1.0e-13L,
              "derived front quantities (relative)");
  mt::CheckLE(label + ".state1_is_wind_at_front", w.wind, kRoundingGate,
              "state 1 against the wind (relative)");
  mt::CheckLE(label + ".state3_from_state2", w.ejecta, kRoundingGate, "state 3 against D rho2");
  mt::Check(w.zero_phi == w.points, label + ".exact_zero_components",
            mt::Text("%ld of %ld", w.zero_phi, w.points));
  mt::Check(w.tags_ok == w.points, label + ".tags_0_0_1",
            mt::Text("%ld of %ld", w.tags_ok, w.points));
}

}  // namespace

int main() {
  // ---- default construction: 65 colatitudes x the 61 standard cuts.
  {
    const Parameters p;
    Worst w;
    const int n_theta = 64;
    for (int cut = 0; cut < mt::kCutCount; ++cut) {
      for (int k = 0; k <= n_theta; ++k) {
        Accumulate(p, mt::kHalfPi * k / n_theta, cut * mt::kCutInterval_s, &w);
      }
    }
    Report("default", w);
  }

  // ---- the front close to the outer boundary (R0 = 45 R_sun, t = 0).
  {
    Parameters p;
    p.R0_Rsun = 45.0;
    Worst w;
    for (int k = 0; k <= 256; ++k) Accumulate(p, mt::kHalfPi * k / 256, 0.0, &w);
    Report("R0_45", w);
  }

  // ---- the alternative jump frame of the sheared variant: local normal of
  // the sheared front, kappa = 6 (the largest integer shear for which a fast
  // shock exists everywhere); one full period of theta'.
  {
    Parameters p;
    p.kappa = 6.0;
    p.jump_normal_rule = JumpNormalRule::kShearedFront;
    Worst w;
    for (double time_s : {0.0, 1800.0, 3600.0}) {
      for (int k = 0; k < 400; ++k) {
        Accumulate(p, -mt::kHalfPi + 2.0 * mt::kHalfPi * (k + 0.5) / 400, time_s, &w);
      }
    }
    Report("sheared_frame_kappa_6", w);
  }

  // ---- for kappa = 0 the two jump frames are the same construction.
  {
    Parameters a, b;
    b.jump_normal_rule = JumpNormalRule::kShearedFront;
    bool identical = true;
    for (int k = 0; k <= 16; ++k) {
      const FrontData fa = ComputeFrontData(a, mt::kHalfPi * k / 16, 1800.0);
      const FrontData fb = ComputeFrontData(b, mt::kHalfPi * k / 16, 1800.0);
      identical = identical && fa.downstream == fb.downstream && fa.normal_r == fb.normal_r &&
                  fa.normal_theta == fb.normal_theta && fa.normal_is_geometric &&
                  fb.normal_is_geometric;
    }
    mt::Check(identical, "kappa_0.jump_frames_identical");
  }

  // ---- refusals.
  {
    Parameters p;
    p.gamma = 1.0;
    MANU_EXPECT_THROW(ComputeFrontData(p, 0.3, 0.0), ErrorKind::kInvalidInput, "refuse.gamma_1");
    p = Parameters();
    p.A = 1.0;
    MANU_EXPECT_THROW(ComputeFrontData(p, 0.3, 0.0), ErrorKind::kInvalidInput, "refuse.A_1");
    p = Parameters();
    p.f_c = 1.0;
    MANU_EXPECT_THROW(ComputeFrontData(p, 0.3, 0.0), ErrorKind::kInvalidInput, "refuse.f_c_1");
    p = Parameters();
    p.D = 0.0;
    MANU_EXPECT_THROW(Validate(p), ErrorKind::kInvalidInput, "refuse.D_0");
    p = Parameters();
    p.n_w = -1.0;
    MANU_EXPECT_THROW(Validate(p), ErrorKind::kInvalidInput, "refuse.n_w_negative");
    p = Parameters();
    p.rho0_kg_m3 = std::nan("");
    MANU_EXPECT_THROW(Validate(p), ErrorKind::kInvalidInput, "refuse.rho0_nan");
    p = Parameters();
    MANU_EXPECT_THROW(ComputeFrontData(p, 0.3, -1.0e4), ErrorKind::kInvalidInput,
                      "refuse.time_before_front_exists");
    MANU_EXPECT_THROW(ComputeFrontData(p, std::nan(""), 0.0), ErrorKind::kInvalidInput,
                      "refuse.theta_nan");
    // A front slower than the fast speed relative to the wind has no fast
    // shock: V = 7.0e5 m/s gives u1 = 1.0e5 m/s < c_f1 = 1.15e5 m/s at the apex.
    p.V_m_s = 7.0e5;
    MANU_EXPECT_THROW(ComputeFrontData(p, 0.0, 0.0), ErrorKind::kNoRoot, "refuse.subfast_front");
  }

  return mt::Finish("manufactured.jump");
}
