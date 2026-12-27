// tests/test_uct.cpp -- upwind constrained-transport (UCT) coefficients of
// the face solvers (amps_mhd/face_solver.hpp, struct UctCoefficients;
// proposal draft 3.1 §6 and A4).
//
// What is tested, and against what:
//
//   A. Flux identity (the property the shared edge voltage relies on).  For
//      BOTH tangential components c the SI induction flux returned by
//      SolveFace must equal, evaluated HERE directly in SI from the input
//      states and the returned coefficients,
//        a- (u_L B_cL - Bn v_cL) + a+ (u_R B_cR - Bn v_cR) - (d+ B_cR - d- B_cL).
//      Checked for the built-in solvers "hll" and "hlld" on random states,
//      with Bn of both signs, exactly zero and very small; every HLLD branch
//      must be reached (a branch that is never reached is a FAIL of the
//      coverage row, not a pass by default).
//   B. Weights: a- + a+ = 1; reflection x -> -x swaps the two sides.
//   C. Published closed forms.  For HLLD the coefficients are derived in the
//      library from the solver's own tangential algebra.  They are compared
//      with the closed forms of Mignone & Del Zanna (2021, J. Comput. Phys.
//      424, 109748), written HERE from the paper and using only the wave
//      speeds (S_L, S_R, S_M), recomputed here from A3:
//        lambda*_s = S_M -+ |Bn|/sqrt(mu0 rho*_s),  rho*_s = rho_s (S_s - u_s)/(S_s - S_M),
//        nu_s = (lambda*_s + S_s)/(|lambda*_s| + |S_s|),
//        nu*  = (lambda*_R + lambda*_L)/(|lambda*_R| + |lambda*_L|),
//        chi_s = (u_s - S_M)(S_s - S_M)/(lambda*_s + S_s - 2 S_M),
//        a- = (1 + nu*)/2, a+ = (1 - nu*)/2,
//        d_s = (nu_s - nu*) chi_s / 2 + (|lambda*_s| - nu* lambda*_s)/2.
//      Cases in which the library used its documented coincident limit, a
//      fallback, or Bn = 0 are excluded here (the paper treats those limits
//      differently; A covers them).
//   D. A solver that supplies no coefficients gets the two-wave values of
//      its own outer speeds, flagged as not provided; non-finite
//      coefficients from a solver are refused.
//
// Units: d = 1e-17 kg m^-3, u = 1e6 m s^-1, p* = d u^2, B* = sqrt(mu0 p*).
// Test states are O(1) in these units; the induction flux unit is u B*.
// Tolerances (fixed before the first run): A 1e-12 of the flux unit; B 1e-13;
// C 1e-9 of the speed unit u (the closed forms divide by differences of wave
// speeds); D exact.
//
// Output: "PASS|FAIL <name> | measured | threshold" per check and a SUMMARY
// line; exit status 1 if any check fails.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <random>
#include <string>

#include "amps_mhd/face_solver.hpp"
#include "amps_mhd/riemann.hpp"

using namespace AMPS::MHD;

namespace {

constexpr double kD = 1e-17, kU = 1e6;
const double kP = kD * kU * kU;
const double kB = std::sqrt(kMu0 * kP);

int g_pass = 0, g_fail = 0;
void Check(const std::string& name, double measured, double threshold) {
  const bool ok = std::isfinite(measured) && measured <= threshold;
  std::printf("%s %s | %.6e | %.6e\n", ok ? "PASS" : "FAIL", name.c_str(), measured, threshold);
  (ok ? g_pass : g_fail)++;
}

struct Case {
  FaceInput in;
};

// Random admissible pair.  `kind` selects the normal-field regime and the
// speed range so that every branch occurs.
Case Draw(std::mt19937_64& rng, int kind) {
  std::uniform_real_distribution<double> u01(0.0, 1.0), sym(-1.0, 1.0);
  Case c;
  const double vscale = (kind % 3 == 2) ? 6.0 : 1.5;  // every third case allows supersonic faces
  for (Primitive* q : {&c.in.minus, &c.in.plus}) {
    q->rho = kD * std::pow(10.0, sym(rng));
    q->p = kP * std::pow(10.0, 1.5 * sym(rng) - 0.5);
    q->v = {kU * vscale * sym(rng), kU * 1.5 * sym(rng), kU * 1.5 * sym(rng)};
    q->B = {0.0, kB * 2.0 * sym(rng), kB * 2.0 * sym(rng)};
  }
  double bn = kB * 2.0 * sym(rng);
  if (kind % 8 == 6) bn = 0.0;                       // exact three-wave limit
  if (kind % 8 == 7) bn = kB * 1e-8 * sym(rng);      // very small, both signs
  if (kind % 16 == 4) {                              // nearly equal states, slow flow: double-star branches
    c.in.plus = c.in.minus;
    c.in.plus.v.x = c.in.minus.v.x = kU * 0.2 * sym(rng);
    c.in.plus.B.y += kB * 0.1 * sym(rng);
    c.in.plus.v.z += kU * 0.1 * sym(rng);
  }
  c.in.Bn_T = bn;
  c.in.minus.B.x = c.in.plus.B.x = bn;
  c.in.face_speed_m_s = 0.0;
  return c;
}

// The identity of part A, evaluated in SI; returns the larger error of the
// two components in units of u B*.
double IdentityError(const FaceInput& in, const FaceFlux& f) {
  const UctCoefficients& k = f.uct;
  const Primitive& L = in.minus;
  const Primitive& R = in.plus;
  const double bn = in.Bn_T;
  const double f1 = k.a_minus * (L.v.x * L.B.y - bn * L.v.y) + k.a_plus * (R.v.x * R.B.y - bn * R.v.y) -
                    (k.d_plus * R.B.y - k.d_minus * L.B.y);
  const double f2 = k.a_minus * (L.v.x * L.B.z - bn * L.v.z) + k.a_plus * (R.v.x * R.B.z - bn * R.v.z) -
                    (k.d_plus * R.B.z - k.d_minus * L.B.z);
  return std::max(std::fabs(f1 - f.induction_t1), std::fabs(f2 - f.induction_t2)) / (kU * kB);
}

// Reflection x -> -x: sides swapped, normal velocity and normal field reversed.
FaceInput Mirror(const FaceInput& in) {
  FaceInput m;
  m.minus = in.plus;
  m.plus = in.minus;
  m.minus.v.x = -in.plus.v.x;
  m.plus.v.x = -in.minus.v.x;
  m.Bn_T = -in.Bn_T;
  m.minus.B.x = m.plus.B.x = m.Bn_T;
  m.face_speed_m_s = 0.0;
  return m;
}

// A solver outside the library that supplies no coefficients (two-wave flux
// with the Davis bounds), and one that supplies non-finite coefficients.
class PlainSolver final : public FaceSolver {
 public:
  explicit PlainSolver(bool poison) : poison_(poison) {}
  std::string Name() const override { return poison_ ? "test.uct-poison" : "test.uct-plain"; }
  std::string Description() const override { return "test solver for the UCT contract"; }
  Result<FaceFrameFlux> Solve(const FaceFrameProblem& p) const override {
    const auto b = DavisBounds(p);
    if (!b.ok()) return b.error();
    FaceFrameFlux f = HllFaceFrameFlux(p, b.value());
    f.uct = UctCoefficients{};  // not provided
    if (poison_) {
      f.uct.provided = true;
      f.uct.d_plus = std::nan("");
    }
    return f;
  }

 private:
  bool poison_;
};

}  // namespace

int main() {
  const int kCases = 40000;
  for (const char* name : {"hll", "hlld"}) {
    const auto found = FaceSolverRegistry::Global().Find(name);
    if (!found.ok()) {
      std::printf("FAIL uct.%s.registered | 1 | 0\n", name);
      ++g_fail;
      continue;
    }
    SolverOptions opt;
    opt.solver = found.value();
    std::mt19937_64 rng(20261218);
    std::array<long, kBranchCount> reached{};
    std::array<double, kBranchCount> worst{};
    double worst_sum = 0.0, worst_mirror = 0.0, worst_closed = 0.0, min_d = 0.0;
    long solved = 0, refused = 0, not_provided = 0, fallbacks = 0, degenerate = 0, closed_cases = 0;
    for (int n = 0; n < kCases; ++n) {
      const Case c = Draw(rng, n);
      const auto r = SolveFace(c.in, opt);
      if (!r.ok()) {
        ++refused;
        continue;
      }
      ++solved;
      const FaceFlux& f = r.value();
      if (!f.uct.provided) ++not_provided;
      if (f.fallback != FallbackReason::none) ++fallbacks;
      if (f.degenerate_limit) ++degenerate;
      const int b = static_cast<int>(f.branch);
      ++reached[b];
      worst[b] = std::max(worst[b], IdentityError(c.in, f));
      worst_sum = std::max(worst_sum, std::fabs(f.uct.a_minus + f.uct.a_plus - 1.0));
      min_d = std::min(min_d, std::min(f.uct.d_minus, f.uct.d_plus) / kU);
      // B: mirror symmetry.
      const auto rm = SolveFace(Mirror(c.in), opt);
      if (rm.ok()) {
        const UctCoefficients& k = f.uct;
        const UctCoefficients& m = rm.value().uct;
        worst_mirror = std::max({worst_mirror, std::fabs(k.a_minus - m.a_plus), std::fabs(k.a_plus - m.a_minus),
                                 std::fabs(k.d_minus - m.d_plus) / kU, std::fabs(k.d_plus - m.d_minus) / kU});
      } else {
        worst_mirror = std::nan("");
      }
      // C: published closed forms (HLLD interior branches, regular cases).
      if (std::string(name) == "hlld" && f.fallback == FallbackReason::none && !f.degenerate_limit &&
          c.in.Bn_T != 0.0 && f.S_left < 0.0 && f.S_right > 0.0) {
        const double SL = f.S_left, SR = f.S_right, SM = f.S_contact;
        const double rsL = c.in.minus.rho * (SL - c.in.minus.v.x) / (SL - SM);
        const double rsR = c.in.plus.rho * (SR - c.in.plus.v.x) / (SR - SM);
        const double lL = SM - std::fabs(c.in.Bn_T) / std::sqrt(kMu0 * rsL);
        const double lR = SM + std::fabs(c.in.Bn_T) / std::sqrt(kMu0 * rsR);
        const double nuL = (lL + SL) / (std::fabs(lL) + std::fabs(SL));
        const double nuR = (lR + SR) / (std::fabs(lR) + std::fabs(SR));
        const double den = std::fabs(lR) + std::fabs(lL);
        // Skip cases whose closed form is ill-conditioned: both rotational
        // speeds at the face, or a rotational wave within 1e-6 of its fast wave.
        const bool conditioned = den > 1e-6 * (SR - SL) && (lL - SL) > 1e-6 * (SR - SL) && (SR - lR) > 1e-6 * (SR - SL);
        if (conditioned) {
          const double nus = (lR + lL) / den;
          const double chiL = (c.in.minus.v.x - SM) * (SL - SM) / (lL + SL - 2.0 * SM);
          const double chiR = (c.in.plus.v.x - SM) * (SR - SM) / (lR + SR - 2.0 * SM);
          const double aL = 0.5 * (1.0 + nus), aR = 0.5 * (1.0 - nus);
          const double dL = 0.5 * (nuL - nus) * chiL + 0.5 * (std::fabs(lL) - nus * lL);
          const double dR = 0.5 * (nuR - nus) * chiR + 0.5 * (std::fabs(lR) - nus * lR);
          ++closed_cases;
          worst_closed = std::max({worst_closed, std::fabs(aL - f.uct.a_minus), std::fabs(aR - f.uct.a_plus),
                                   std::fabs(dL - f.uct.d_minus) / kU, std::fabs(dR - f.uct.d_plus) / kU});
        }
      }
    }
    const std::string tag = std::string("uct.") + name;
    std::printf("INFO %s solved=%ld refused=%ld fallbacks=%ld degenerate_limit=%ld closed_form_cases=%ld min_d_over_u=%.3e\n",
                tag.c_str(), solved, refused, fallbacks, degenerate, closed_cases, min_d);
    Check(tag + ".solved_fraction_missing", 1.0 - static_cast<double>(solved) / kCases, 0.0);
    Check(tag + ".coefficients_provided_missing", static_cast<double>(not_provided), 0.0);
    for (int b = 0; b < kBranchCount; ++b) {
      if (reached[b] == 0) continue;
      Check(tag + ".identity." + BranchName(static_cast<Branch>(b)), worst[b], 1e-12);
    }
    // Coverage: the branches each solver can return.
    const bool is_hlld = std::string(name) == "hlld";
    for (Branch b : {Branch::left_exterior, Branch::right_exterior, Branch::hll_fan, Branch::left_star,
                     Branch::left_double_star, Branch::right_double_star, Branch::right_star,
                     Branch::zero_bn_left_star, Branch::zero_bn_right_star}) {
      const bool hll_only = b == Branch::hll_fan;
      const bool exterior = b == Branch::left_exterior || b == Branch::right_exterior;
      if (!is_hlld && !hll_only && !exterior) continue;
      if (is_hlld && hll_only) continue;  // reached only through a fallback; reported in INFO
      Check(tag + ".branch_reached." + BranchName(b), reached[static_cast<int>(b)] > 0 ? 0.0 : 1.0, 0.0);
    }
    Check(tag + ".weights_sum_to_one", worst_sum, 1e-13);
    Check(tag + ".mirror_symmetry", worst_mirror, 1e-13);
    if (is_hlld) {
      Check(tag + ".closed_form_cases_missing", closed_cases > 1000 ? 0.0 : 1.0, 0.0);
      Check(tag + ".published_closed_forms", worst_closed, 1e-9);
    }
  }

  // D: contract for solvers that supply nothing, or garbage.
  {
    std::mt19937_64 rng(7);
    SolverOptions plain, poison;
    plain.solver = std::make_shared<const PlainSolver>(false);
    poison.solver = std::make_shared<const PlainSolver>(true);
    double worst = 0.0;
    long flagged = 0, refused = 0, n_ok = 0;
    for (int n = 0; n < 2000; ++n) {
      const Case c = Draw(rng, n);
      const auto r = SolveFace(c.in, plain);
      if (r.ok()) {
        ++n_ok;
        const FaceFlux& f = r.value();
        if (f.uct.provided) ++flagged;
        const UctCoefficients h = HllUctCoefficients(f.S_left, f.S_right);
        worst = std::max({worst, std::fabs(h.a_minus - f.uct.a_minus), std::fabs(h.a_plus - f.uct.a_plus),
                          std::fabs(h.d_minus - f.uct.d_minus), std::fabs(h.d_plus - f.uct.d_plus)});
      }
      const auto p = SolveFace(c.in, poison);
      if (!p.ok() && p.error().code == Code::nonphysical) ++refused;
    }
    Check("uct.default.two_wave_values", worst, 0.0);
    Check("uct.default.flagged_as_provided", static_cast<double>(flagged), 0.0);
    Check("uct.default.cases_missing", n_ok == 2000 ? 0.0 : 1.0, 0.0);
    Check("uct.nonfinite_refused_missing", static_cast<double>(2000 - refused), 0.0);
    // Two-wave helper: limiting values.
    const UctCoefficients up = HllUctCoefficients(1.0, 3.0), dn = HllUctCoefficients(-3.0, -1.0),
                          zero = HllUctCoefficients(0.0, 0.0), mid = HllUctCoefficients(-1.0, 3.0);
    Check("uct.two_wave.upwind_minus", std::fabs(up.a_minus - 1.0) + std::fabs(up.a_plus) + std::fabs(up.d_minus) + std::fabs(up.d_plus), 0.0);
    Check("uct.two_wave.upwind_plus", std::fabs(dn.a_plus - 1.0) + std::fabs(dn.a_minus) + std::fabs(dn.d_minus) + std::fabs(dn.d_plus), 0.0);
    Check("uct.two_wave.zero_speeds_centred", std::fabs(zero.a_minus - 0.5) + std::fabs(zero.a_plus - 0.5) + std::fabs(zero.d_minus), 0.0);
    Check("uct.two_wave.interior", std::fabs(mid.a_minus - 0.75) + std::fabs(mid.a_plus - 0.25) + std::fabs(mid.d_minus - 0.75) + std::fabs(mid.d_plus - 0.75), 0.0);
  }

  std::printf("SUMMARY PASS=%d FAIL=%d\n", g_pass, g_fail);
  return g_fail == 0 ? 0 : 1;
}
