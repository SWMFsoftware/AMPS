// test_gas_riemann.cpp -- exact gas Riemann solver and piston face.
//
// Oracles:
//   * published exact star states of Toro (2009), Table 4.2 for the five
//     standard tests of Table 4.1 (gamma = 1.4), quoted to 5-6 digits;
//   * manufactured problems: pick (p*, u*) and build left/right states that
//     reach them through prescribed shock/rarefaction branches;
//   * symmetry (mirror problems give u* = mean velocity);
//   * the closed-form sudden-piston solution (Section 9.2).

#include <cmath>
#include <cstdio>

#include "amps_mhd_reference/gas_riemann.hpp"
#include "amps_mhd_reference/planar_jump.hpp"
#include "test_support.hpp"

namespace ref = AMPS::MHD::Reference;

namespace {

void TestToro() {
  struct Case {
    const char* name;
    ref::GasState1D L, R;
    double p_star, u_star;  // Toro Table 4.2
    double p_tol, u_tol;    // half a unit in the last published digit
    bool rounded_inputs;    // inputs are themselves rounded published values
  };
  const Case cases[] = {
      {"Toro 1 (Sod)", {1.0, 0.0, 1.0}, {0.125, 0.0, 0.1}, 0.30313, 0.92745, 5e-6, 5e-6, false},
      {"Toro 2 (123)", {1.0, -2.0, 0.4}, {1.0, 2.0, 0.4}, 0.00189, 0.0, 5e-6, 5e-6, false},
      {"Toro 3", {1.0, 0.0, 1000.0}, {1.0, 0.0, 0.01}, 460.894, 19.5975, 5e-4, 5e-5, false},
      {"Toro 4", {1.0, 0.0, 0.01}, {1.0, 0.0, 100.0}, 46.0950, -6.19633, 5e-5, 5e-6, false},
      {"Toro 5", {5.99924, 19.5975, 460.894}, {5.99242, -6.19633, 46.0950}, 1691.64,
       8.68975, 5e-3, 5e-6, true},
  };
  for (const Case& c : cases) {
    const ref::GasRiemannStar s = ref::SolveGasRiemannStar(c.L, c.R, 1.4);
    // Input-rounding uncertainty of the published answer.  Test 5 uses the
    // 6-digit-ROUNDED star states of tests 3 and 4 as inputs, while the
    // tabulated answer follows from the unrounded states; p* ~ (v_L - v_R)^2
    // amplifies the rounding.  Perturb every non-zero input by half a unit in
    // its last published digit (relative 5e-6 bounds it for 6 digits) over all
    // 2^6 sign corners and take the largest change of p*, u*.  Inputs that are
    // exact (tests 1-4: integers and short decimals) are not perturbed.
    double dp_in = 0.0, du_in = 0.0;
    if (c.rounded_inputs) {
      for (int mask = 0; mask < 64; ++mask) {
        auto bump = [mask](double v, int bit) {
          return v * (1.0 + ((mask >> bit) & 1 ? 5e-6 : -5e-6));
        };
        const ref::GasState1D L{bump(c.L.rho_kg_m3, 0), bump(c.L.v_m_s, 1), bump(c.L.p_Pa, 2)};
        const ref::GasState1D R{bump(c.R.rho_kg_m3, 3), bump(c.R.v_m_s, 4), bump(c.R.p_Pa, 5)};
        const ref::GasRiemannStar q = ref::SolveGasRiemannStar(L, R, 1.4);
        dp_in = std::fmax(dp_in, std::fabs(q.p_Pa - s.p_Pa));
        du_in = std::fmax(du_in, std::fabs(q.u_m_s - s.u_m_s));
      }
    }
    std::printf("%s: p*=%.9g u*=%.9g (%d Newton iterations; input-rounding spread "
                "dp=%.2e du=%.2e)\n",
                c.name, s.p_Pa, s.u_m_s, s.newton_iterations, dp_in, du_in);
    EXPECT_ABS(s.p_Pa, c.p_star, c.p_tol + dp_in, std::string(c.name) + " p*");
    EXPECT_ABS(s.u_m_s, c.u_star, c.u_tol + du_in, std::string(c.name) + " u*");
  }
}

// Wave functions written out independently of the solver kernel for the
// manufactured problems.
double ShockF(double p, double rho, double pk, double g) {
  const double A = 2.0 / ((g + 1.0) * rho), B = (g - 1.0) / (g + 1.0) * pk;
  return (p - pk) * std::sqrt(A / (p + B));
}
double RareF(double p, double rho, double pk, double g) {
  const double a = std::sqrt(g * pk / rho);
  return 2.0 * a / (g - 1.0) * (std::pow(p / pk, (g - 1.0) / (2.0 * g)) - 1.0);
}

void TestManufactured() {
  const double g = 5.0 / 3.0;
  const double rho = 1e-17;
  // Pressures straddle p* so each side follows the intended branch.
  struct Case {
    const char* name;
    double pL, pR, p_star, u_star;
  };
  const Case cases[] = {
      {"two shocks", 1.0e-5, 2.0e-5, 5.0e-5, 3.0e5},
      {"two rarefactions", 4.0e-5, 6.0e-5, 1.0e-5, -2.0e5},
      {"left shock, right rarefaction", 1.0e-5, 9.0e-5, 4.0e-5, 1.0e5},
      {"weak (acoustic) jump", 1.0e-5, 1.000001e-5, 1.0000004e-5, 1.0},
  };
  for (const Case& c : cases) {
    const double fL = c.p_star > c.pL ? ShockF(c.p_star, rho, c.pL, g) : RareF(c.p_star, rho, c.pL, g);
    const double fR = c.p_star > c.pR ? ShockF(c.p_star, rho, c.pR, g) : RareF(c.p_star, rho, c.pR, g);
    // u* = vL - fL(p*) = vR + fR(p*).
    const ref::GasState1D L{rho, c.u_star + fL, c.pL};
    const ref::GasState1D R{rho, c.u_star - fR, c.pR};
    const ref::GasRiemannStar s = ref::SolveGasRiemannStar(L, R, g);
    EXPECT_REL(s.p_Pa, c.p_star, 1e-13, std::string(c.name) + " p*");
    // Velocity tolerance relative to the velocity scale of the problem.
    const double vscale = std::fabs(L.v_m_s) + std::fabs(R.v_m_s) + std::sqrt(g * c.pL / rho);
    EXPECT_ABS(s.u_m_s, c.u_star, 1e-13 * vscale, std::string(c.name) + " u*");
  }
}

void TestSymmetryAndTrivial() {
  const double g = 5.0 / 3.0;
  const ref::GasState1D L{2e-17, 3e5, 2e-5}, R{2e-17, -3e5, 2e-5};
  const ref::GasRiemannStar s = ref::SolveGasRiemannStar(L, R, g);
  EXPECT_ABS(s.u_m_s, 0.0, 1e-9, "mirror problem u* = 0");
  const ref::GasRiemannStar t = ref::SolveGasRiemannStar(L, L, g);
  EXPECT_TRUE(t.trivial && t.p_Pa == L.p_Pa && t.u_m_s == L.v_m_s,
              "identical states give the state itself");
  // (States are named variables: braces do not protect commas in macro args.)
  const ref::GasState1D vac_L{1.0, -10.0, 0.1}, vac_R{1.0, 10.0, 0.1};
  EXPECT_THROW_KIND(ref::SolveGasRiemannStar(vac_L, vac_R, 1.4),
                    ref::ErrorKind::kNonPhysicalState, "vacuum generation");
  const ref::GasState1D neg_L{-1.0, 0.0, 0.1}, pos_R{1.0, 0.0, 0.1};
  EXPECT_THROW_KIND(ref::SolveGasRiemannStar(neg_L, pos_R, 1.4),
                    ref::ErrorKind::kInvalidInput, "negative density");
}

void TestPistonFace() {
  const double g = 5.0 / 3.0, rho1 = 1e-17, a1 = 1.4e6, p1 = rho1 * a1 * a1 / g;
  // Gas at rest, wall at U = a1: the closed-form wall pressure/density must
  // equal the exact sudden-piston shock state.
  const ref::PistonFaceSolution w = ref::SolvePistonFace(ref::GasState1D{rho1, 0.0, p1}, a1, g);
  const ref::SuddenPistonSolution ex = ref::SuddenPistonShock(g, rho1, p1, a1);
  std::printf("piston face: p*=%.17g (exact p2 %.17g) rho*=%.17g (exact rho2 %.17g)\n", w.p_Pa,
              ex.p2_Pa, w.rho_star_kg_m3, ex.rho2_kg_m3);
  EXPECT_REL(w.p_Pa, ex.p2_Pa, 1e-14, "wall pressure = p2");
  EXPECT_REL(w.rho_star_kg_m3, ex.rho2_kg_m3, 1e-14, "wall density = rho2");
  EXPECT_TRUE(w.shock, "compressive wall gives a shock");
  // One-sided problem == mirrored two-sided problem (gas moving, both branches).
  for (double wall : {-3.0e5, 0.0, 2.0e5, 2.0e6}) {
    const ref::GasState1D R{3e-17, 1.0e5, 2.5e-5};
    const ref::GasState1D L{R.rho_kg_m3, 2.0 * wall - R.v_m_s, R.p_Pa};
    const ref::PistonFaceSolution one = ref::SolvePistonFace(R, wall, g);
    const ref::GasRiemannStar two = ref::SolveGasRiemannStar(L, R, g);
    EXPECT_REL(one.p_Pa, two.p_Pa, 1e-13, "one-sided vs mirrored p*, w=" + amhd_reference_test::Num(wall));
    EXPECT_ABS(two.u_m_s, wall, 1e-12 * (std::fabs(wall) + 1e6), "mirrored u* = w");
  }
  const ref::GasState1D rest{rho1, 0.0, p1};
  EXPECT_THROW_KIND(ref::SolvePistonFace(rest, -1.0e7, g),
                    ref::ErrorKind::kNonPhysicalState, "wall withdrawing into vacuum");
}

}  // namespace

int main() {
  TestToro();
  TestManufactured();
  TestSymmetryAndTrivial();
  TestPistonFace();
  return amhd_reference_test::Finish("test_gas_riemann");
}
