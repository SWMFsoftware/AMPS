// test_planar_jump.cpp -- unit tests of SolveFastShock, ComputeJumpResiduals,
// FastMagnetosonicSpeed and SuddenPistonShock.
//
// Oracles used (in order of the AGENTS.md hierarchy):
//   * frozen specification values (Appendix E1 compressions to 17 digits,
//     Section 10A downstream speeds, Section 9.2 piston separation);
//   * closed forms: gas-dynamic normal-shock relations, the parallel-field
//     identity, the sudden-piston Mach root (4 + sqrt(52))/6;
//   * conservation identities: lab-frame [F - V U] residuals of the returned
//     states and of an exact contact discontinuity.

#include <cmath>
#include <cstdio>

#include "amps_mhd_reference/planar_jump.hpp"
#include "amps_mhd_reference/units.hpp"
#include "test_support.hpp"

namespace ref = AMPS::MHD::Reference;
namespace U = AMPS::MHD::Reference::BenchmarkUnits;

namespace {

// Acceptance from the brief: compression to <= 1e-12 relative, every residual
// <= 1e-12 of its flux scale.
constexpr double kCompressionRelTol = 1.0e-12;
constexpr double kResidualTol = 1.0e-12;
// Two independent closed forms evaluated in double/long double agree to a few
// ulp; 1e-13 leaves a factor ~400 over DBL_EPSILON.
constexpr double kClosedFormRelTol = 1.0e-13;

ref::PlanarPrimitiveSI FixtureUpstream() {
  // Appendix E1 primitive order (rho, p, vx, vy, vz, By, Bz) in fixture units:
  // (1, 0.18, 0, 0.1, -0.05, 0.8, 0.4).
  const double Bs = U::FieldUnit_T();
  ref::PlanarPrimitiveSI s;
  s.rho_kg_m3 = 1.0 * U::kDensity_kg_m3;
  s.p_Pa = 0.18 * U::kPressure_Pa;
  s.v_m_s = {0.0, 0.1 * U::kVelocity_m_s, -0.05 * U::kVelocity_m_s};
  s.Bt_T = {0.8 * Bs, 0.4 * Bs};
  return s;
}

void PrintShock(const char* label, const ref::FastShockSolution& s) {
  const double Bs = U::FieldUnit_T();
  std::printf("%s\n", label);
  std::printf("  compression r          = %.17g (long double %.21Lg; bisection %d it, "
              "bracket width %.3e)\n",
              s.compression_ratio, s.compression_ratio_ld, s.bisection_iterations,
              s.root_bracket_width);
  std::printf("  downstream (fixture units) rho=%.15g p=%.15g v=(%.15g, %.15g, %.15g) "
              "Bt=(%.15g, %.15g)\n",
              s.downstream.rho_kg_m3 / U::kDensity_kg_m3,
              s.downstream.p_Pa / U::kPressure_Pa,
              s.downstream.v_m_s[0] / U::kVelocity_m_s,
              s.downstream.v_m_s[1] / U::kVelocity_m_s,
              s.downstream.v_m_s[2] / U::kVelocity_m_s, s.downstream.Bt_T[0] / Bs,
              s.downstream.Bt_T[1] / Bs);
  std::printf("  downstream lab v_x     = %.6f km/s\n", s.downstream.v_m_s[0] / 1e3);
  std::printf("  residuals (|R|/scale)  =");
  for (double r : s.residuals.normalized) std::printf(" %.2e", r);
  std::printf("  (max %.2e)\n", s.residuals.max_normalized);
  std::printf("  entropy jump ln(p rho^-g) = %.6e; u1=%.6e cf1=%.6e | cf2=%.6e u2=%.6e "
              "vAn2=%.6e m/s\n",
              s.entropy_jump, s.u1_m_s, s.cf1_m_s, s.cf2_m_s, s.u2_m_s, s.vAn2_m_s);
}

void TestFixtureShocks() {
  const double Bs = U::FieldUnit_T();
  const double Vs = 2.6 * U::kVelocity_m_s;
  struct Case {
    const char* name;
    double Bn_fixture;
    double expected_r;
    double expected_v2x_km_s;  // Section 10A, quoted to 0.01 km/s
  };
  const Case cases[] = {
      {"oblique Bn=0.57 B*", 0.57, 2.4023259037158251, 1517.72},
      {"perpendicular Bn=0", 0.0, 2.5334093932227955, 1573.72},
  };
  for (const Case& c : cases) {
    const ref::FastShockSolution s =
        ref::SolveFastShock(FixtureUpstream(), c.Bn_fixture * Bs, Vs, U::kGamma,
                            U::kMu0_H_m, 2.2, 2.8);
    PrintShock(c.name, s);
    EXPECT_REL(s.compression_ratio, c.expected_r, kCompressionRelTol,
               std::string(c.name) + " compression vs Appendix E1");
    for (std::size_t k = 0; k < ref::kJumpComponentCount; ++k)
      EXPECT_TRUE(s.residuals.normalized[k] <= kResidualTol,
                  std::string(c.name) + " residual component " + std::to_string(k) +
                      " = " + amhd_reference_test::Num(s.residuals.normalized[k]));
    EXPECT_TRUE(s.entropy_increases, std::string(c.name) + " entropy must increase");
    EXPECT_TRUE(s.upstream_superfast, std::string(c.name) + " u1 > cf1");
    EXPECT_TRUE(s.downstream_subfast, std::string(c.name) + " cf2 > u2");
    EXPECT_TRUE(s.downstream_superalfvenic, std::string(c.name) + " u2 > |vAn2|");
    EXPECT_TRUE(s.compression_within_limit, std::string(c.name) + " 1 < r < 4");
    EXPECT_TRUE(s.IsAdmissibleFastShock(), std::string(c.name) + " admissible");
    EXPECT_TRUE(s.scan_roots == 1, std::string(c.name) + " unique root in bracket");
    // v2x = V_s (1 - 1/r) because v1x = 0.
    EXPECT_REL(s.downstream.v_m_s[0], Vs * (1.0 - 1.0 / c.expected_r), kClosedFormRelTol,
               std::string(c.name) + " v2x = Vs(1 - 1/r)");
    // Section 10A quotes 0.01 km/s: half a unit of the last digit = 5 m/s.
    EXPECT_ABS(s.downstream.v_m_s[0] / 1e3, c.expected_v2x_km_s, 0.005,
               std::string(c.name) + " v2x vs Section 10A [km/s]");
    // Normal field is continuous by construction; perpendicular case keeps
    // the tangential velocity unchanged (Bn = 0 decouples it).
    if (c.Bn_fixture == 0.0) {
      EXPECT_TRUE(s.downstream.v_m_s[1] == FixtureUpstream().v_m_s[1] &&
                      s.downstream.v_m_s[2] == FixtureUpstream().v_m_s[2],
                  "Bn = 0: tangential velocity continuous");
      EXPECT_REL(s.downstream.Bt_T[0] / FixtureUpstream().Bt_T[0], c.expected_r,
                 kClosedFormRelTol, "Bn = 0: B_t compresses with r");
    }
  }
}

void TestHydrodynamicLimit() {
  // Bn = 0, Bt = 0: SolveFastShock must reproduce the gas normal-shock
  // relations r = (g+1)M^2/((g-1)M^2+2), p2/p1 = 1 + 2g(M^2-1)/(g+1).
  const double g = U::kGamma;
  ref::PlanarPrimitiveSI up;
  up.rho_kg_m3 = 1e-17;
  up.p_Pa = 1.176e-5;
  const double a1 = std::sqrt(g * up.p_Pa / up.rho_kg_m3);
  for (double M : {1.2, 1.868517, 3.0, 10.0}) {
    const double Vs = M * a1;
    const double r_exact = (g + 1.0) * M * M / ((g - 1.0) * M * M + 2.0);
    const double pr_exact = 1.0 + 2.0 * g * (M * M - 1.0) / (g + 1.0);
    const ref::FastShockSolution s = ref::SolveFastShock(
        up, 0.0, Vs, g, U::kMu0_H_m, 1.0 + 1e-6, 0.999999 * (g + 1.0) / (g - 1.0));
    EXPECT_REL(s.compression_ratio, r_exact, kClosedFormRelTol,
               "hydro limit compression M=" + amhd_reference_test::Num(M));
    EXPECT_REL(s.downstream.p_Pa / up.p_Pa, pr_exact, kClosedFormRelTol,
               "hydro limit pressure ratio M=" + amhd_reference_test::Num(M));
    EXPECT_TRUE(s.residuals.max_normalized <= kResidualTol, "hydro limit residuals");
    EXPECT_TRUE(s.IsAdmissibleFastShock(), "hydro limit admissible");
  }
}

void TestParallelFieldAndPiston() {
  // Section 9.1/9.2: piston at U = a1 = 1.4e6 m/s into gas at rest.  The
  // sudden-piston root, the hydro RH root and the parallel-field RH root
  // (Bn = 0.1 B*, Bt = 0: constant magnetic stress) must all agree.
  const double g = U::kGamma, rho1 = 1e-17, a1 = 1.4e6;
  const double p1 = rho1 * a1 * a1 / g;
  const ref::SuddenPistonSolution pis = ref::SuddenPistonShock(g, rho1, p1, a1);
  ref::PlanarPrimitiveSI up;
  up.rho_kg_m3 = rho1;
  up.p_Pa = p1;
  for (double Bn_fixture : {0.0, 0.1}) {
    const ref::FastShockSolution s =
        ref::SolveFastShock(up, Bn_fixture * U::FieldUnit_T(), pis.shock_speed_m_s, g,
                            U::kMu0_H_m, 1.5, 3.9);
    const std::string tag = "piston Bn=" + amhd_reference_test::Num(Bn_fixture) + " B*";
    EXPECT_REL(s.compression_ratio, pis.compression, kClosedFormRelTol, tag + " compression");
    EXPECT_REL(s.downstream.p_Pa, pis.p2_Pa, kClosedFormRelTol, tag + " p2");
    EXPECT_REL(s.downstream.v_m_s[0], a1, kClosedFormRelTol, tag + " downstream speed = U");
    EXPECT_TRUE(s.downstream.Bt_T[0] == 0.0 && s.downstream.Bt_T[1] == 0.0,
                tag + " no switch-on field");
    EXPECT_TRUE(s.residuals.max_normalized <= kResidualTol, tag + " residuals");
    EXPECT_TRUE(s.IsAdmissibleFastShock(), tag + " admissible");
  }
}

void TestSuddenPiston() {
  const double g = 5.0 / 3.0, rho1 = 1e-17, a1 = 1.4e6;
  const double p1 = rho1 * a1 * a1 / g;
  const ref::SuddenPistonSolution s = ref::SuddenPistonShock(g, rho1, p1, a1);
  const double M_exact = (4.0 + std::sqrt(52.0)) / 6.0;
  std::printf("sudden piston: M=%.17g Vs=%.17g m/s rho2/rho1=%.17g p2/p1=%.17g\n", s.mach,
              s.shock_speed_m_s, s.compression, s.pressure_ratio);
  std::printf("  separation(180 s)=%.6f Mm, wall work(180 s)=%.9e J/m2, residuals "
              "%.1e %.1e %.1e\n",
              s.Separation_m(180.0) / 1e6, s.WallWork_J_m2(180.0), s.mach_equation_residual,
              s.mass_flux_residual, s.momentum_flux_residual);
  EXPECT_REL(s.mach, M_exact, 1e-15, "M = (4 + sqrt 52)/6");
  EXPECT_REL(s.mach, 1.868517, 5e-7 / 1.868517, "M quoted 1.868517");
  EXPECT_REL(s.a1_m_s, a1, 1e-15, "a1 recovered");
  // Section 9.2 quotes 218.87 Mm and the brief 218.866 Mm: half a unit of the
  // last quoted digit is 500 m.
  EXPECT_ABS(s.Separation_m(180.0), 218.866e6, 500.0, "separation at 180 s");
  EXPECT_TRUE(s.mach_equation_residual <= 1e-15, "Mach equation residual");
  EXPECT_TRUE(s.mass_flux_residual <= 1e-15, "mass-flux residual");
  EXPECT_TRUE(s.momentum_flux_residual <= 1e-15, "momentum-flux residual");
  EXPECT_THROW_KIND(ref::SuddenPistonShock(g, rho1, p1, 0.0),
                    ref::ErrorKind::kInvalidInput, "U = 0 refused");
  EXPECT_THROW_KIND(ref::SuddenPistonShock(1.0, rho1, p1, a1),
                    ref::ErrorKind::kInvalidInput, "gamma = 1 refused");
}

void TestContactResiduals() {
  // Appendix E1 contact: Bn = 0.57, p = 0.18, v = (0.55, 0.1, -0.05),
  // Bt = (0.8, 0.4), rho 2.4 | 1, moving with 0.55 u.  All seven residuals
  // vanish identically (only rho jumps); evaluated values must be round-off.
  const double Bs = U::FieldUnit_T();
  ref::PlanarPrimitiveSI L, R;
  L.rho_kg_m3 = 2.4 * U::kDensity_kg_m3;
  R.rho_kg_m3 = 1.0 * U::kDensity_kg_m3;
  for (ref::PlanarPrimitiveSI* s : {&L, &R}) {
    s->p_Pa = 0.18 * U::kPressure_Pa;
    s->v_m_s = {0.55 * U::kVelocity_m_s, 0.1 * U::kVelocity_m_s, -0.05 * U::kVelocity_m_s};
    s->Bt_T = {0.8 * Bs, 0.4 * Bs};
  }
  const ref::JumpResiduals r = ref::ComputeJumpResiduals(
      R, L, 0.57 * Bs, 0.55 * U::kVelocity_m_s, U::kGamma, U::kMu0_H_m);
  EXPECT_TRUE(r.max_normalized <= 1e-15,
              "contact residual max " + amhd_reference_test::Num(r.max_normalized));
  // A contact moving at the wrong speed must show a clear mass residual.
  const ref::JumpResiduals wrong = ref::ComputeJumpResiduals(
      R, L, 0.57 * Bs, 0.56 * U::kVelocity_m_s, U::kGamma, U::kMu0_H_m);
  EXPECT_TRUE(wrong.normalized[ref::kJumpMass] > 1e-3, "mis-moving contact detected");
}

void TestFastSpeed() {
  ref::PlanarPrimitiveSI s;
  s.rho_kg_m3 = 1e-17;
  s.p_Pa = 1e-5;
  const double g = U::kGamma, mu0 = U::kMu0_H_m;
  const double a = std::sqrt(g * s.p_Pa / s.rho_kg_m3);
  EXPECT_REL(ref::FastMagnetosonicSpeed(s, 0.0, g, mu0), a, 1e-15, "cf = a without field");
  // Parallel field: cf = max(a, vAn).
  const double Bn_small = 0.5 * a * std::sqrt(mu0 * s.rho_kg_m3);
  const double Bn_large = 2.0 * a * std::sqrt(mu0 * s.rho_kg_m3);
  EXPECT_REL(ref::FastMagnetosonicSpeed(s, Bn_small, g, mu0), a, 1e-15, "cf = a (vAn < a)");
  EXPECT_REL(ref::FastMagnetosonicSpeed(s, Bn_large, g, mu0), 2.0 * a, 1e-15,
             "cf = vAn (vAn > a)");
  // Perpendicular field: cf^2 = a^2 + vA^2.
  s.Bt_T = {Bn_small, 0.0};
  EXPECT_REL(ref::FastMagnetosonicSpeed(s, 0.0, g, mu0), a * std::sqrt(1.25), 1e-15,
             "cf^2 = a^2 + vA^2 (perpendicular)");
}

void TestRefusals() {
  const double Bs = U::FieldUnit_T();
  const double Vs = 2.6 * U::kVelocity_m_s;
  const ref::PlanarPrimitiveSI up = FixtureUpstream();
  EXPECT_THROW_KIND(ref::SolveFastShock(up, 0.57 * Bs, Vs, U::kGamma, U::kMu0_H_m, 3.0, 3.5),
                    ref::ErrorKind::kNoRoot, "bracket without root");
  EXPECT_THROW_KIND(ref::SolveFastShock(up, 0.57 * Bs, Vs, U::kGamma, U::kMu0_H_m, 1.0, 2.8),
                    ref::ErrorKind::kInvalidInput, "bracket containing r = 1");
  EXPECT_THROW_KIND(ref::SolveFastShock(up, 0.57 * Bs, Vs, U::kGamma, U::kMu0_H_m, 2.2, 25.0),
                    ref::ErrorKind::kInvalidInput, "bracket across the Alfven singularity");
  EXPECT_THROW_KIND(ref::SolveFastShock(up, 0.57 * Bs, -Vs, U::kGamma, U::kMu0_H_m, 2.2, 2.8),
                    ref::ErrorKind::kInvalidInput, "negative shock speed");
  ref::PlanarPrimitiveSI bad = up;
  bad.p_Pa = -1.0;
  EXPECT_THROW_KIND(ref::SolveFastShock(bad, 0.57 * Bs, Vs, U::kGamma, U::kMu0_H_m, 2.2, 2.8),
                    ref::ErrorKind::kInvalidInput, "negative upstream pressure");
  bad = up;
  bad.v_m_s[0] = 3.0 * U::kVelocity_m_s;  // upstream outruns the shock
  EXPECT_THROW_KIND(ref::SolveFastShock(bad, 0.57 * Bs, Vs, U::kGamma, U::kMu0_H_m, 2.2, 2.8),
                    ref::ErrorKind::kInvalidInput, "shock does not overtake upstream");
}

}  // namespace

int main() {
  TestFixtureShocks();
  TestHydrodynamicLimit();
  TestParallelFieldAndPiston();
  TestSuddenPiston();
  TestContactResiduals();
  TestFastSpeed();
  TestRefusals();
  return amhd_reference_test::Finish("test_planar_jump");
}
