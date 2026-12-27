// tests/test_face_kernel.cpp -- verification of the ideal-MHD face kernel
// (amps_mhd/riemann.hpp: SolveFace, SolveMovingWall, PhysicalFlux) for BOTH
// the built-in solvers "hll" and "hlld" (looked up by name).  Proposal draft 3.1, §7 and A3.
//
// Independent oracle
//   The reference below evaluates the exact ideal-MHD flux through a face
//   moving with speed w, G = F(U) - w U, directly in SI units (tesla, mu0
//   explicit, no Heaviside rescaling, no Galilean transform), from the
//   textbook conservation law
//     F_rho = rho u
//     F_m   = rho u v + (p + B^2/(2 mu0)) n - B_n B / mu0
//     F_E   = (E + p + B^2/(2 mu0)) u - B_n (v.B) / mu0
//     F_Bt  = u B_t - B_n v_t,   E = p/(gamma-1) + rho v^2/2 + B^2/(2 mu0).
//   It shares no code with riemann.cpp.  The exact gas-dynamic wall
//   pressure is solved here with an own Newton iteration (shock) or the
//   closed-form isentropic relation (rarefaction), and the Newton result is
//   checked against the Rankine-Hugoniot conditions.
//
// Units (proposal E1 style): d = 1e-17 kg m^-3, u = 1e6 m s^-1,
//   p* = d u^2 = 1e-5 Pa, B* = sqrt(mu0 p*) T, mu0 = AMPS::MHD::kMu0,
//   gamma = 5/3.  Flux units: mass d u, momentum p*, energy p* u, induction
//   B* u.  All test states are O(1) in these units, so an error expressed in
//   flux units is also a relative error with respect to the natural flux
//   scale; "relative" tolerances below are measured this way (dividing by a
//   component that may be exactly zero, e.g. the mass flux of a contact, is
//   avoided by construction).
//
// Output: one line per check, "PASS|FAIL|DIAG <name> | measured | threshold".
// DIAG lines are recorded measurements with no vote.  The program returns 1
// if any check FAILs.
//
// Floating-point assumptions: IEEE binary64, round to nearest, no
// -ffast-math.  The "exact"/bitwise checks (5, 7) compare results of the
// same kernel arithmetic and assume no FMA contraction (-ffp-contract=off or
// an ISA without FMA, e.g. the x86-64 baseline).
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "amps_mhd/riemann.hpp"

using namespace AMPS::MHD;

namespace {

// The two built-in solvers whose closed forms and fan structure this test
// knows.  They are obtained from the solver registry by name (no hard-wired
// dispatch in the library); a future solver gets the generic contract of
// tests/test_solver_registry.cpp and a closed-form test of its own.
enum class SolverKind { hll, hlld };
const char* SolverName(SolverKind k) { return k == SolverKind::hll ? "hll" : "hlld"; }
FaceSolverPtr SolverOf(SolverKind k) {
  auto r = FindFaceSolver(SolverName(k));
  if (!r.ok()) {
    std::fprintf(stderr, "built-in solver missing: %s\n", r.error().Describe().c_str());
    std::abort();
  }
  return r.value();
}

// ---------------------------------------------------------------------------
// Units and named tolerances
// ---------------------------------------------------------------------------
constexpr double kGamma = 5.0 / 3.0;
constexpr double kDensityUnit = 1e-17;  // d, kg m^-3
constexpr double kSpeedUnit = 1e6;      // u, m s^-1
const double kPressureUnit = kDensityUnit * kSpeedUnit * kSpeedUnit;  // p* = 1e-5 Pa
const double kFieldUnit = std::sqrt(kMu0 * kPressureUnit);            // B*, T
constexpr double kEps = std::numeric_limits<double>::epsilon();

// 1. Equal states -> physical flux.  States and |w| are O(1..5) in units, so
//    flux components are <= O(10^2) flux units and the ~50 rounding steps of
//    the kernel give <= ~1e-13 (typically ~1e-15).  A logic error (sign,
//    missing term, unit conversion) produces >= 1e-3.  Integrator-specified.
constexpr double kConsistencyTol = 1e-12;
// Reported Davis bounds vs. independent textbook fast speed; both are
//    accurate to a few eps of the O(1..5) speed for these non-degenerate
//    states.
constexpr double kSpeedTol = 1e-12;
// 2. Moving-face identity.  (a) identical face-frame inputs: only the order
//    of the transform arithmetic differs (|w| <= 3 units): <= ~1e-14.
//    (b) boosted lab frame: face-frame inputs differ by rounding of
//    (v+V)-(w+V) (~eps*|V|, |V| <= 3) propagated through O(10) Jacobian
//    entries: <= ~1e-13.  Integrator-specified 1e-12.
constexpr double kGalileanTol = 1e-12;
// 3. Exact stationary/translating contacts: HLLD reproduces F(U_L)=F(U_R)
//    up to rounding of O(1) star-state formulas: ~1e-15.  Spec: 1e-13.
constexpr double kContactTol = 1e-13;
// HLL on a contact must be visibly diffusive: S_L S_R (U_R-U_L)/(S_R-S_L) is
//    O(0.1..1) flux units for the O(1) jumps used; anything below 1e-6 means
//    HLL resolved the contact exactly, i.e. a solver substitution.
constexpr double kHllDiffusionDetectable = 1e-6;
// Reference self-consistency of an exact discontinuity (F(U_L) == F(U_R)):
//    rounding of O(1) reference arithmetic only.
constexpr double kReferenceSelfTol = 1e-14;
// 4. Exact rotational discontinuity through a face moving with the wave:
//    rounding of the double-star formulas, ~1e-15.  Spec: 1e-12.
constexpr double kRotationalTol = 1e-12;
// 5. Supersonic upwinding vs reference (bitwise vs PhysicalFlux separately).
constexpr double kUpwindTol = 1e-12;
// 6. Mirror symmetry: the mirrored problem is evaluated with re-associated
//    sums (e.g. A_R u_R - A_L u_L), so agreement is to rounding, ~1e-15.
//    Spec: 1e-13 relative (to flux units).
constexpr double kMirrorTol = 1e-13;
// 7. Moving wall.
//    Same-arithmetic comparison (wall stress vs independent SolveFace call):
//    identical operations; 4 eps allows one differently-rounded operation.
constexpr double kSameArithmeticTol = 4.0 * kEps;
//    Closed-form HLL/HLLD wall pressure p0 + rho0 w (c_f + 2w) (derived in
//    the comment of CheckMovingWall) vs kernel: rounding only.
constexpr double kWallClosedFormTol = 1e-12;
//    The integrator's brief asked for |rel| <= 25% between the HLL wall
//    pressure at w = a and the exact gas Riemann wall pressure.  That gate is
//    unattainable for ANY correct HLL with Davis bounds: the single-face
//    mirror-state value has the closed form p0 + rho0 w (c_f + 2w), i.e.
//    p/p0 = 1 + gamma (M + 2 M^2) = 6 at M = 1 against the exact 4.114
//    (+45.8%).  The single-face wall pressure is not the converged piston
//    pressure (the wall cell adjusts; §9.2 scores the converged speed and
//    work).  The row is therefore a DIAGNOSTIC report; the kernel is gated
//    by the closed form above (kWallClosedFormTol) and by the first-order
//    convergence below.  Recorded as a test-design correction for owner
//    review (DECISIONS.md, item 12).
//    First-order convergence of the wall overpressure as w -> 0 (M = w/a).
//    Closed forms (c_f = a): dp_hll = rho0 a^2 (M + 2 M^2) and the exact
//    piston overpressure dp_exact = rho0 a^2 M (k M + sqrt(1 + k^2 M^2)),
//    k = (gamma+1)/4 = 2/3, so e(M) = |dp_hll - dp_exact|/dp_exact =
//    (4/3) M + O(M^2) and the observed order between M and M/2 is exactly
//    0.925, 0.962, 0.981, 0.991, 0.995 for M = 1/8 ... 1/128.  0.9 is below
//    all of these and still rejects an O(1) error in the leading acoustic
//    term (order ~0, as the reported vA = 2a case shows).
constexpr double kWallMinOrder = 0.9;
//    Exact-oracle self-check (Newton + Rankine-Hugoniot residuals).
constexpr double kOracleTol = 1e-12;

// ---------------------------------------------------------------------------
// Reporting
// ---------------------------------------------------------------------------
int g_pass = 0, g_fail = 0, g_diag = 0;

void Report(const std::string& name, bool ok, const std::string& measured,
            const std::string& threshold) {
  std::printf("%s %s | %s | %s\n", ok ? "PASS" : "FAIL", name.c_str(), measured.c_str(),
              threshold.c_str());
  ++(ok ? g_pass : g_fail);
}

void Diag(const std::string& name, const std::string& measured) {
  std::printf("DIAG %s | %s\n", name.c_str(), measured.c_str());
  ++g_diag;
}

std::string Fmt(const char* fmt, double x) {
  char buf[64];
  std::snprintf(buf, sizeof buf, fmt, x);
  return buf;
}
std::string E3(double x) { return Fmt("%.3e", x); }

// ---------------------------------------------------------------------------
// Flux vectors and the independent SI reference
// ---------------------------------------------------------------------------
using F7 = std::array<double, 7>;  // mass, m_n, m_t1, m_t2, energy, B_t1, B_t2
const char* const kComp[7] = {"mass", "mom_n", "mom_t1", "mom_t2", "energy", "ind_t1", "ind_t2"};

F7 FluxUnits() {
  const double fm = kDensityUnit * kSpeedUnit, fp = kPressureUnit, fe = kPressureUnit * kSpeedUnit,
               fb = kFieldUnit * kSpeedUnit;
  return {fm, fp, fp, fp, fe, fb, fb};
}

F7 ToF7(const FaceFlux& f) {
  return {f.mass, f.momentum.x, f.momentum.y, f.momentum.z, f.energy, f.induction_t1,
          f.induction_t2};
}

bool AllFinite(const F7& a) {
  for (double x : a)
    if (!std::isfinite(x)) return false;
  return true;
}

// Max over components of |a-b| / flux unit; `which` receives the component.
double ErrUnits(const F7& a, const F7& b, int* which = nullptr) {
  const F7 unit = FluxUnits();
  double worst = 0.0;
  int arg = 0;
  for (int k = 0; k < 7; ++k) {
    const double e = std::fabs(a[k] - b[k]) / unit[k];
    if (!(e <= worst)) {  // also propagates NaN as "worst"
      worst = e;
      arg = k;
    }
  }
  if (which) *which = arg;
  return worst;
}

namespace ref {

// Exact flux of state q through a face moving with speed w along n = x,
// G = F(U) - w U, SI.  Bn replaces q.B.x (the shared normal field).
F7 Flux(const Primitive& q, double Bn, double w) {
  const double rho = q.rho, p = q.p;
  const double vx = q.v.x, vy = q.v.y, vz = q.v.z;
  const double Bx = Bn, By = q.B.y, Bz = q.B.z;
  const double B2 = Bx * Bx + By * By + Bz * Bz;
  const double pmag = B2 / (2.0 * kMu0);
  const double ptot = p + pmag;
  const double E = p / (kGamma - 1.0) + 0.5 * rho * (vx * vx + vy * vy + vz * vz) + pmag;
  const double vdotB = vx * Bx + vy * By + vz * Bz;
  F7 g;
  g[0] = rho * vx - w * rho;
  g[1] = rho * vx * vx + ptot - Bx * Bx / kMu0 - w * rho * vx;
  g[2] = rho * vx * vy - Bx * By / kMu0 - w * rho * vy;
  g[3] = rho * vx * vz - Bx * Bz / kMu0 - w * rho * vz;
  g[4] = (E + ptot) * vx - Bx * vdotB / kMu0 - w * E;
  g[5] = vx * By - Bx * vy - w * By;
  g[6] = vx * Bz - Bx * vz - w * Bz;
  return g;
}

// Fast magnetosonic speed, textbook form
//   c_f^2 = [a^2 + vA^2 + sqrt((a^2 + vA^2)^2 - 4 a^2 vAn^2)] / 2
// (deliberately NOT the sum-of-squares form used by the kernel; adequate for
// the non-degenerate states of this file).
double FastSpeed(const Primitive& q, double Bn) {
  const double a2 = kGamma * q.p / q.rho;
  const double vA2 = (Bn * Bn + q.B.y * q.B.y + q.B.z * q.B.z) / (kMu0 * q.rho);
  const double vAn2 = Bn * Bn / (kMu0 * q.rho);
  const double s = a2 + vA2;
  return std::sqrt(0.5 * (s + std::sqrt(std::fmax(0.0, s * s - 4.0 * a2 * vAn2))));
}

}  // namespace ref

// Dimensionless state -> SI primitive (B.x set to the normal field).
Primitive Prim(double rho, double p, double vx, double vy, double vz, double bn, double by,
               double bz) {
  Primitive q;
  q.rho = rho * kDensityUnit;
  q.p = p * kPressureUnit;
  q.v = {vx * kSpeedUnit, vy * kSpeedUnit, vz * kSpeedUnit};
  q.B = {bn * kFieldUnit, by * kFieldUnit, bz * kFieldUnit};
  return q;
}

SolverOptions Options(SolverKind k) {
  SolverOptions o;
  o.solver = SolverOf(k);
  o.gamma = kGamma;
  o.mu0 = kMu0;
  return o;
}

FaceInput Face(const Primitive& L, const Primitive& R, double bn_T, double w) {
  FaceInput in;
  in.minus = L;
  in.plus = R;
  in.Bn_T = bn_T;
  in.face_speed_m_s = w;
  return in;
}

// Face-frame flux F' -> inertial flux through the face moving with w (A3).
F7 MovingFaceTransform(const F7& f, double w) {
  return {f[0], f[1] + w * f[0], f[2], f[3], f[4] + w * f[1] + 0.5 * w * w * f[0], f[5], f[6]};
}

// Deterministic generator: std::mt19937_64 has a standard-specified output
// sequence; doubles are formed from the top 53 bits (std::uniform_real_
// distribution is implementation-defined and therefore not used).
class Rng {
 public:
  explicit Rng(std::uint64_t seed) : engine_(seed) {}
  double Uniform(double lo, double hi) {
    const double u = static_cast<double>(engine_() >> 11) * 0x1.0p-53;
    return lo + (hi - lo) * u;
  }

 private:
  std::mt19937_64 engine_;
};

struct Problem {
  Primitive L, R;
  double bn_T = 0.0, w = 0.0;
};

Primitive RandomState(Rng& g) {
  // Separate statements: function-argument evaluation order is unspecified.
  const double rho = g.Uniform(0.2, 3.0);
  const double p = g.Uniform(0.05, 3.0);
  const double vx = g.Uniform(-2.0, 2.0);
  const double vy = g.Uniform(-2.0, 2.0);
  const double vz = g.Uniform(-2.0, 2.0);
  const double by = g.Uniform(-2.0, 2.0);
  const double bz = g.Uniform(-2.0, 2.0);
  return Prim(rho, p, vx, vy, vz, 0.0, by, bz);
}

Problem RandomProblem(Rng& g) {
  Problem pr;
  pr.L = RandomState(g);
  pr.R = RandomState(g);
  const double select = g.Uniform(0.0, 1.0);
  const double bn = g.Uniform(-1.5, 1.5);
  pr.bn_T = (select < 0.2 ? 0.0 : bn) * kFieldUnit;  // 20% exactly zero normal field
  pr.L.B.x = pr.R.B.x = pr.bn_T;
  pr.w = g.Uniform(-3.0, 3.0) * kSpeedUnit;
  return pr;
}

const SolverKind kKinds[2] = {SolverKind::hll, SolverKind::hlld};

// ---------------------------------------------------------------------------
// 0. Generator determinism (precondition of every seeded check)
// ---------------------------------------------------------------------------
void CheckGenerator() {
  std::mt19937_64 e;  // default seed 5489; C++ [rand.predef] fixes the 10000th output
  for (int i = 1; i < 10000; ++i) e();
  const std::uint64_t v = e();
  Report("generator.mt19937_64_10000th", v == 9981545732273789042ULL, std::to_string(v),
         "9981545732273789042 (C++ standard)");
}

// ---------------------------------------------------------------------------
// 1. Consistency: equal states -> physical flux
// ---------------------------------------------------------------------------
struct NamedState {
  const char* name;
  Primitive q;
};

std::vector<NamedState> ConsistencyStates() {
  return {
      {"subsonic_bn+", Prim(1.0, 0.6, 0.3, -0.2, 0.1, 0.8, 0.5, -0.4)},
      {"subsonic_bn-", Prim(0.8, 1.1, -0.25, 0.15, -0.3, -0.7, -0.3, 0.6)},
      {"supersonic_right_moving", Prim(0.7, 0.3, 4.0, 0.5, -0.3, -0.6, 0.2, 0.3)},
      {"supersonic_left_moving", Prim(1.3, 0.9, -4.5, 0.1, 0.2, 0.5, -0.3, 0.1)},
      {"bn_zero", Prim(1.0, 1.0, 0.2, 0.3, -0.1, 0.0, 0.7, 0.2)},
      {"hydro_B_zero", Prim(1.2, 0.8, -0.4, 0.2, 0.0, 0.0, 0.0, 0.0)},
      {"parallel_vA_gt_a", Prim(1.0, 0.1, 0.1, 0.0, 0.0, 1.5, 0.0, 0.0)},
      {"at_rest_bn+", Prim(1.0, 0.6, 0.0, 0.0, 0.0, 0.8, 0.3, 0.1)},
  };
}

void CheckConsistency() {
  const double ws[] = {0.0, 0.37, -1.2, 5.5};  // face speeds, units of u
  for (SolverKind kind : kKinds) {
    for (const NamedState& st : ConsistencyStates()) {
      for (double what : ws) {
        const double w = what * kSpeedUnit;
        const auto r = SolveFace(Face(st.q, st.q, st.q.B.x, w), Options(kind));
        const std::string name = std::string("consistency[") + SolverName(kind) + "," + st.name +
                                 ",w=" + Fmt("%g", what) + "]";
        if (!r.ok()) {
          Report(name, false, "error: " + r.error().Describe(), "a flux");
          continue;
        }
        const FaceFlux& f = r.value();
        int k = 0;
        const double err = ErrUnits(ToF7(f), ref::Flux(st.q, st.q.B.x, w), &k);
        const double cf = ref::FastSpeed(st.q, st.q.B.x);
        const double un = st.q.v.x - w;
        const double speed_err =
            std::fmax(std::fabs(f.S_left - (un - cf)), std::fabs(f.S_right - (un + cf))) /
            kSpeedUnit;
        const bool ok = AllFinite(ToF7(f)) && err <= kConsistencyTol && speed_err <= kSpeedTol;
        std::string m = "flux err " + E3(err) + " (" + kComp[k] + "), Davis-bound err " +
                        E3(speed_err) + ", branch " + BranchName(f.branch) + ", fallback " +
                        FallbackName(f.fallback) + (f.degenerate_limit ? ", degenerate_limit" : "");
        if (kind == SolverKind::hlld && f.fallback != FallbackReason::none)
          m += " [HLLD branch UNVERIFIED: HLL fallback]";
        Report(name, ok, m,
               "flux <= " + E3(kConsistencyTol) + " flux units, speeds <= " + E3(kSpeedTol) + " u");
      }
    }
  }
  // PhysicalFlux itself against the reference.
  double worst = 0.0;
  for (const NamedState& st : ConsistencyStates())
    for (double what : ws) {
      const double w = what * kSpeedUnit;
      const FaceFlux f = PhysicalFlux(st.q, st.q.B.x, w, kGamma, kMu0);
      worst = std::fmax(worst, ErrUnits(ToF7(f), ref::Flux(st.q, st.q.B.x, w)));
    }
  Report("consistency.PhysicalFlux_vs_reference", worst <= kConsistencyTol,
         "worst " + E3(worst) + " over 32 state/face-speed pairs",
         "<= " + E3(kConsistencyTol) + " flux units");
}

// ---------------------------------------------------------------------------
// 2. Galilean / moving-face identity
// ---------------------------------------------------------------------------
void CheckGalilean() {
  constexpr int kPairs = 1000;
  for (SolverKind kind : kKinds) {
    Rng g(0x5EEDF00DULL);  // same problems for both solvers
    double worst_a = 0.0, worst_b = 0.0;
    int by_reason[6] = {0, 0, 0, 0, 0, 0};  // indexed by FallbackReason
    int bad_a = 0, bad_b = 0, refused = 0, fallbacks = 0, flips_b = 0, first_bad_a = -1,
        first_bad_b = -1;
    for (int i = 0; i < kPairs; ++i) {
      const Problem pr = RandomProblem(g);
      const double V = g.Uniform(-3.0, 3.0) * kSpeedUnit;
      const auto G = SolveFace(Face(pr.L, pr.R, pr.bn_T, pr.w), Options(kind));
      // (a) same problem with velocities shifted by -w on a fixed face.
      Primitive Ls = pr.L, Rs = pr.R;
      Ls.v.x -= pr.w;
      Rs.v.x -= pr.w;
      const auto Fp = SolveFace(Face(Ls, Rs, pr.bn_T, 0.0), Options(kind));
      // (b) whole problem boosted by V (lab velocities and face speed).
      Primitive Lb = pr.L, Rb = pr.R;
      Lb.v.x += V;
      Rb.v.x += V;
      const auto Gb = SolveFace(Face(Lb, Rb, pr.bn_T, pr.w + V), Options(kind));
      if (G.ok() != Fp.ok() || G.ok() != Gb.ok()) {
        ++bad_a;
        if (first_bad_a < 0) first_bad_a = i;
        continue;
      }
      if (!G.ok()) {
        ++refused;
        continue;
      }
      const FaceFlux &f = G.value(), &fp = Fp.value(), &fb = Gb.value();
      if (f.fallback != FallbackReason::none) {
        ++fallbacks;
        ++by_reason[static_cast<int>(f.fallback)];
      }
      const double ea = ErrUnits(ToF7(f), MovingFaceTransform(ToF7(fp), pr.w));
      const bool same_decision = f.branch == fp.branch && f.fallback == fp.fallback &&
                                 f.degenerate_limit == fp.degenerate_limit &&
                                 std::fabs(f.S_left - fp.S_left) <= kSpeedTol * kSpeedUnit &&
                                 std::fabs(f.S_right - fp.S_right) <= kSpeedTol * kSpeedUnit &&
                                 std::fabs(f.S_contact - fp.S_contact) <= kSpeedTol * kSpeedUnit;
      worst_a = std::fmax(worst_a, ea);
      if (!(ea <= kGalileanTol) || !same_decision || !AllFinite(ToF7(f))) {
        ++bad_a;
        if (first_bad_a < 0) first_bad_a = i;
      }
      // Boost law of G = F - wU: mass and tangential components invariant,
      // G_mn -> G_mn + V G_rho, G_E -> G_E + V G_mn + V^2 G_rho / 2.
      const F7 g1 = ToF7(f);
      const F7 expect_b = {g1[0], g1[1] + V * g1[0], g1[2], g1[3],
                           g1[4] + V * g1[1] + 0.5 * V * V * g1[0], g1[5], g1[6]};
      const double eb = ErrUnits(ToF7(fb), expect_b);
      if (fb.branch != f.branch || fb.fallback != f.fallback) ++flips_b;
      worst_b = std::fmax(worst_b, eb);
      if (!(eb <= kGalileanTol)) {
        ++bad_b;
        if (first_bad_b < 0) first_bad_b = i;
      }
    }
    const std::string s = SolverName(kind);
    std::string reasons;
    for (int k = 1; k < 6; ++k)
      if (by_reason[k] > 0)
        reasons += std::string(" ") + FallbackName(static_cast<FallbackReason>(k)) + "=" +
                   std::to_string(by_reason[k]);
    if (kind == SolverKind::hlld)
      Diag("galilean.hlld_fallback_reasons", "random-state HLLD fallbacks:" +
                                                 (reasons.empty() ? std::string(" none") : reasons) +
                                                 " (HLLD unverified on those faces)");
    Report("galilean.shift_identity[" + s + "]", bad_a == 0,
           "worst " + E3(worst_a) + " over " + std::to_string(kPairs) + " seeded pairs (" +
               std::to_string(refused) + " refused by both, " + std::to_string(fallbacks) +
               " HLL fallbacks), violations " + std::to_string(bad_a) +
               (first_bad_a >= 0 ? " first #" + std::to_string(first_bad_a) : ""),
           "<= " + E3(kGalileanTol) + " flux units, identical branch/fallback/speeds");
    Report("galilean.boost_identity[" + s + "]", bad_b == 0,
           "worst " + E3(worst_b) + ", decision flips " + std::to_string(flips_b) +
               ", violations " + std::to_string(bad_b) +
               (first_bad_b >= 0 ? " first #" + std::to_string(first_bad_b) : ""),
           "<= " + E3(kGalileanTol) + " flux units");
  }
}

// ---------------------------------------------------------------------------
// 3. Exact stationary and translating contacts
// ---------------------------------------------------------------------------
struct TwoStateCase {
  std::string name;
  Primitive L, R;
  double bn_T, w;
};

std::vector<TwoStateCase> ContactCases() {
  std::vector<TwoStateCase> c;
  // (a) Entropy contact, Bn != 0: only rho jumps (p, v, B continuous), u = w.
  for (double bn : {0.9, -0.9}) {
    c.push_back({std::string("entropy_contact_static_bn") + (bn > 0 ? "+" : "-"),
                 Prim(1.0, 0.6, 0.0, 0.2, -0.1, bn, 0.4, 0.3),
                 Prim(0.25, 0.6, 0.0, 0.2, -0.1, bn, 0.4, 0.3), bn * kFieldUnit, 0.0});
    c.push_back({std::string("entropy_contact_translating_bn") + (bn > 0 ? "+" : "-"),
                 Prim(1.0, 0.5, 0.7, -0.3, 0.25, bn * 0.6 / 0.9, 0.2, -0.5),
                 Prim(0.4, 0.5, 0.7, -0.3, 0.25, bn * 0.6 / 0.9, 0.2, -0.5),
                 bn * 0.6 / 0.9 * kFieldUnit, 0.7 * kSpeedUnit});
  }
  // (b) Tangential discontinuity, Bn = 0: rho, p, v_t, B_t jump with equal
  //     total pressure p + B_t^2/(2 mu0), i.e. p_R = p_L + (|b_L|^2-|b_R|^2)/2
  //     in units (B*^2/(2 mu0) = p*/2).
  {
    const double pL = 0.8, bL1 = 0.6, bL2 = -0.2, bR1 = -0.1, bR2 = 0.9;
    const double pR = pL + 0.5 * ((bL1 * bL1 + bL2 * bL2) - (bR1 * bR1 + bR2 * bR2));
    c.push_back({"tangential_discontinuity_static", Prim(1.0, pL, 0.0, 0.3, 0.1, 0.0, bL1, bL2),
                 Prim(0.3, pR, 0.0, -0.5, 0.2, 0.0, bR1, bR2), 0.0, 0.0});
    c.push_back({"tangential_discontinuity_translating",
                 Prim(1.0, pL, -0.45, 0.3, 0.1, 0.0, bL1, bL2),
                 Prim(0.3, pR, -0.45, -0.5, 0.2, 0.0, bR1, bR2), 0.0, -0.45 * kSpeedUnit});
  }
  return c;
}

void CheckContacts() {
  for (const TwoStateCase& c : ContactCases()) {
    const F7 GL = ref::Flux(c.L, c.bn_T, c.w), GR = ref::Flux(c.R, c.bn_T, c.w);
    const double self = ErrUnits(GL, GR);
    Report("contact.reference_self[" + c.name + "]", self <= kReferenceSelfTol,
           "|G(U_L)-G(U_R)| " + E3(self) + ", exact mass flux " + E3(GL[0]),
           "<= " + E3(kReferenceSelfTol) + " (exact discontinuity)");
    const auto h = SolveFace(Face(c.L, c.R, c.bn_T, c.w), Options(SolverKind::hlld));
    const auto l = SolveFace(Face(c.L, c.R, c.bn_T, c.w), Options(SolverKind::hll));
    if (!h.ok() || !l.ok()) {
      Report("contact.hlld_exact[" + c.name + "]", false,
             "error: " + (h.ok() ? l.error().Describe() : h.error().Describe()), "fluxes");
      continue;
    }
    int k = 0;
    const double eh = ErrUnits(ToF7(h.value()), GL, &k);
    const double mass = std::fabs(h.value().mass) / (kDensityUnit * kSpeedUnit);
    const bool fell_back = h.value().fallback != FallbackReason::none;
    Report("contact.hlld_exact[" + c.name + "]", eh <= kContactTol && !fell_back,
           "err " + E3(eh) + " (" + kComp[k] + "), |mass flux| " + E3(mass) + " d u, branch " +
               BranchName(h.value().branch) + ", fallback " + FallbackName(h.value().fallback),
           "<= " + E3(kContactTol) + " flux units, no HLL fallback");
    const double el = ErrUnits(ToF7(l.value()), GL, &k);
    Report("contact.hll_is_diffusive[" + c.name + "]", el >= kHllDiffusionDetectable,
           "HLL err " + E3(el) + " (" + kComp[k] + ")",
           ">= " + E3(kHllDiffusionDetectable) + " (detects solver substitution)");
  }
}

// ---------------------------------------------------------------------------
// 4. Exact rotational (Alfven) discontinuity in its own rest frame
// ---------------------------------------------------------------------------
// Jump conditions in the wave frame (u' = u - S, rho, p, u, |B_t| continuous):
//   rho u' [v_t] = B_n [B_t]/mu0  and  u' [B_t] = B_n [v_t]
//   => u'^2 = B_n^2/(mu0 rho), [v_t] = B_n [B_t] / (mu0 rho u').
// The energy condition rho u' [v^2]/2 = B_n [v.B]/mu0 then holds for any
// rotation angle because |B_t| is continuous (checked numerically below via
// G(U_L) == G(U_R)).  Family eps = -1: S = u - |B_n|/sqrt(mu0 rho) (left
// rotational wave of HLLD, face between U*_L and U**_L); eps = +1: right.
void CheckRotational() {
  const double rho = 1.2, p = 0.7, u = 0.4, b1 = 0.6, b2 = -0.3, v1 = 0.15, v2 = -0.25;
  for (double bn : {0.9, -0.9}) {
    for (int eps : {-1, +1}) {
      for (double phi : {1.5707963267948966, 2.0, 3.141592653589793}) {
        const Primitive L = Prim(rho, p, u, v1, v2, bn, b1, b2);
        const double c = std::cos(phi), s = std::sin(phi);
        const double B1R = (c * b1 - s * b2) * kFieldUnit, B2R = (s * b1 + c * b2) * kFieldUnit;
        const double cAn = std::fabs(L.B.x) / std::sqrt(kMu0 * L.rho);
        const double S = L.v.x + eps * cAn;  // wave (and face) speed, m/s
        const double uprime = L.v.x - S;
        Primitive R = L;
        R.B.y = B1R;
        R.B.z = B2R;
        R.v.y = L.v.y + L.B.x * (B1R - L.B.y) / (kMu0 * L.rho * uprime);
        R.v.z = L.v.z + L.B.x * (B2R - L.B.z) / (kMu0 * L.rho * uprime);
        const std::string name = std::string("rotational[bn") + (bn > 0 ? "+" : "-") +
                                 ",eps=" + (eps > 0 ? "+1" : "-1") + ",phi=" + Fmt("%.4f", phi) +
                                 "]";
        const F7 GL = ref::Flux(L, L.B.x, S), GR = ref::Flux(R, L.B.x, S);
        const double self = ErrUnits(GL, GR);
        Report(name + ".reference_self", self <= kReferenceSelfTol,
               "|G(U_L)-G(U_R)| through the wave-frame face " + E3(self),
               "<= " + E3(kReferenceSelfTol));
        const auto h = SolveFace(Face(L, R, L.B.x, S), Options(SolverKind::hlld));
        const auto l = SolveFace(Face(L, R, L.B.x, S), Options(SolverKind::hll));
        if (!h.ok() || !l.ok()) {
          Report(name + ".hlld_exact", false, "error", "fluxes");
          continue;
        }
        int k = 0;
        const double eh = ErrUnits(ToF7(h.value()), GL, &k);
        const Branch b = h.value().branch;
        const bool side_ok = (eps < 0) ? (b == Branch::left_star || b == Branch::left_double_star)
                                       : (b == Branch::right_star || b == Branch::right_double_star);
        Report(name + ".hlld_exact",
               eh <= kRotationalTol && side_ok && h.value().fallback == FallbackReason::none,
               "err " + E3(eh) + " (" + kComp[k] + "), branch " + BranchName(b) + ", fallback " +
                   FallbackName(h.value().fallback),
               "<= " + E3(kRotationalTol) + " flux units; branch adjacent to the " +
                   (eps < 0 ? "left" : "right") + " rotational wave; no fallback");
        Diag(name + ".hll_error", "HLL err " + E3(ErrUnits(ToF7(l.value()), GL)) +
                                      " flux units (approximate solver, reported only)");
        // Face displaced from the wave by f * c_An, still inside the fan.
        // At the wave itself the double-star state enters the flux only
        // multiplied by S*_K ~ 0, so these probes are what verify U**: for
        // f > 0 the wave lies to the LEFT of the face (exact flux G(U_R)),
        // for f < 0 to the RIGHT (exact flux G(U_L)).  Expected HLLD
        // regions: eps=-1: f<0 -> left_star (or left_exterior), f>0 ->
        // left_double_star; eps=+1: f<0 -> right_double_star, f>0 ->
        // right_star (or right_exterior).
        for (double frac : {-0.3, 0.3}) {
          const double w = S + frac * cAn;
          const F7 exact = frac > 0 ? ref::Flux(R, L.B.x, w) : ref::Flux(L, L.B.x, w);
          const auto o = SolveFace(Face(L, R, L.B.x, w), Options(SolverKind::hlld));
          const std::string oname = name + ".hlld_off_wave[f=" + Fmt("%+.1f", frac) + "]";
          if (!o.ok()) {
            Report(oname, false, "error: " + o.error().Describe(), "a flux");
            continue;
          }
          const Branch ob = o.value().branch;
          bool region_ok = false;
          if (eps < 0 && frac < 0) region_ok = ob == Branch::left_star || ob == Branch::left_exterior;
          if (eps < 0 && frac > 0) region_ok = ob == Branch::left_double_star;
          if (eps > 0 && frac < 0) region_ok = ob == Branch::right_double_star;
          if (eps > 0 && frac > 0) region_ok = ob == Branch::right_star || ob == Branch::right_exterior;
          const double eo = ErrUnits(ToF7(o.value()), exact, &k);
          Report(oname,
                 eo <= kRotationalTol && region_ok && o.value().fallback == FallbackReason::none,
                 "err " + E3(eo) + " (" + kComp[k] + "), branch " + BranchName(ob) +
                     ", fallback " + FallbackName(o.value().fallback),
                 "<= " + E3(kRotationalTol) + " flux units vs G(U_" + (frac > 0 ? "R" : "L") +
                     "); region on the expected side of the wave; no fallback");
        }
      }
    }
  }
}

// ---------------------------------------------------------------------------
// 9. Intermediate fan states through the public moving-face API
// ---------------------------------------------------------------------------
// For a self-similar approximate fan the flux through a face moving with
// speed w inside region K is G(w) = F_K - w U_K (A3 transform of the
// face-frame flux).  Two probes w1 < w2 inside the same region therefore
// return the region's state and flux:
//   U_K = -(G(w2) - G(w1)) / (w2 - w1),   F_K = G(w1) + w1 U_K.
// HLLD (Miyoshi & Kusano 2005) builds every intermediate state from
// Rankine-Hugoniot conditions with PHYSICAL-form fluxes under the
// assumptions u = S_M and total pressure = P* in all star regions, so for
// each of U*_L, U**_L, U**_R, U*_R (or the two B_n = 0 star states):
//   F_rho = rho S_M,  F_mt = rho S_M v_t - B_n B_t/mu0,
//   F_Bt  = S_M B_t - B_n v_t,  F_mn = rho S_M^2 + P* - B_n^2/mu0,
//   F_E   = (E + P*) S_M - B_n (v.B)/mu0,
// with S_M, P* and rho*_K = A_K/(S_K - S_M) recomputed independently here.
// HLL: the probed state and flux must equal the HLL average state
//   U_hll = (S_R U_R - S_L U_L - (F_R - F_L))/(S_R - S_L)
// and F_hll = F_L + S_L (U_hll - U_L), computed from the reference.
// Tolerance: |G| <= ~50 flux units, probes are >= 0.1 u apart (regions
// narrower than kMinRegionWidth are skipped), so differencing amplifies the
// ~1e-15 relative rounding of G to <= ~1e-12 in U_K and ~1e-11 in the
// derived residuals; 1e-10 keeps a 10x margin while a wrong star-state
// formula produces residuals >= 1e-4.
constexpr double kFanTol = 1e-10;
constexpr double kMinRegionWidth = 0.2;  // units of u

namespace ref {
struct FanSpeeds {
  double SL = 0, SR = 0, SM = 0, SsL = 0, SsR = 0, Pstar = 0, rsL = 0, rsR = 0;
};
// Davis bounds, HLLD contact speed, P*, rho*_K and rotational speeds (SI,
// lab frame of a fixed face).
FanSpeeds Speeds(const Primitive& L, const Primitive& R, double Bn) {
  FanSpeeds f;
  const double cL = FastSpeed(L, Bn), cR = FastSpeed(R, Bn);
  f.SL = std::fmin(L.v.x - cL, R.v.x - cR);
  f.SR = std::fmax(L.v.x + cL, R.v.x + cR);
  const double PL = L.p + (Bn * Bn + L.B.y * L.B.y + L.B.z * L.B.z) / (2.0 * kMu0);
  const double PR = R.p + (Bn * Bn + R.B.y * R.B.y + R.B.z * R.B.z) / (2.0 * kMu0);
  const double AL = L.rho * (f.SL - L.v.x), AR = R.rho * (f.SR - R.v.x);
  f.SM = (AR * R.v.x - AL * L.v.x + PL - PR) / (AR - AL);
  f.Pstar = PL + AL * (f.SM - L.v.x);
  f.rsL = AL / (f.SL - f.SM);
  f.rsR = AR / (f.SR - f.SM);
  f.SsL = f.SM - std::fabs(Bn) / std::sqrt(kMu0 * f.rsL);
  f.SsR = f.SM + std::fabs(Bn) / std::sqrt(kMu0 * f.rsR);
  return f;
}
F7 Conserved(const Primitive& q, double Bn) {
  const double B2 = Bn * Bn + q.B.y * q.B.y + q.B.z * q.B.z;
  const double v2 = q.v.x * q.v.x + q.v.y * q.v.y + q.v.z * q.v.z;
  return {q.rho,          q.rho * q.v.x, q.rho * q.v.y, q.rho * q.v.z,
          q.p / (kGamma - 1.0) + 0.5 * q.rho * v2 + B2 / (2.0 * kMu0), q.B.y, q.B.z};
}
}  // namespace ref

void CheckFanStates() {
  std::vector<Problem> problems;
  auto add = [&](const Primitive& L, const Primitive& R) {
    Problem pr;
    pr.L = L;
    pr.R = R;
    pr.bn_T = L.B.x;
    pr.R.B.x = pr.bn_T;
    problems.push_back(pr);
  };
  // Brio & Wu (1988) shock tube in these units, its B_n = 0 variant, an
  // oblique compressive pair and a strong-field pair.
  add(Prim(1.0, 1.0, 0, 0, 0, 0.75, 1.0, 0), Prim(0.125, 0.1, 0, 0, 0, 0.75, -1.0, 0));
  add(Prim(1.0, 1.0, 0, 0, 0, 0.0, 1.0, 0), Prim(0.125, 0.1, 0, 0, 0, 0.0, -1.0, 0));
  add(Prim(1.0, 1.0, 1.5, 0.3, -0.2, 0.8, 0.6, 0.2), Prim(0.5, 0.4, -0.5, -0.1, 0.4, 0.8, -0.3, 0.5));
  add(Prim(1.0, 0.1, 0.2, 0.5, 0.0, -1.2, 1.0, -0.7), Prim(2.0, 0.3, -0.3, -0.4, 0.2, -1.2, -0.5, 0.9));
  Rng g(0xFA11ULL);
  for (int i = 0; i < 300; ++i) {
    Problem pr = RandomProblem(g);
    pr.w = 0.0;  // probes choose their own face speeds
    problems.push_back(pr);
  }
  const F7 unit = FluxUnits();
  const F7 cunit = {kDensityUnit, kDensityUnit * kSpeedUnit, kDensityUnit * kSpeedUnit,
                    kDensityUnit * kSpeedUnit, kPressureUnit, kFieldUnit, kFieldUnit};
  for (SolverKind kind : kKinds) {
    int probed = 0, skipped_narrow = 0, skipped_fallback = 0, bad = 0, branch_bad = 0;
    double worst = 0.0;
    std::string first_bad;
    for (std::size_t ip = 0; ip < problems.size(); ++ip) {
      const Problem& pr = problems[ip];
      const ref::FanSpeeds fs = ref::Speeds(pr.L, pr.R, pr.bn_T);
      struct Region {
        double lo, hi;
        Branch branch;
      };
      std::vector<Region> regions;
      if (kind == SolverKind::hll) {
        regions.push_back({fs.SL, fs.SR, Branch::hll_fan});
      } else if (pr.bn_T == 0.0) {
        regions.push_back({fs.SL, fs.SM, Branch::zero_bn_left_star});
        regions.push_back({fs.SM, fs.SR, Branch::zero_bn_right_star});
      } else {
        if (!(fs.rsL > 0.0 && fs.rsR > 0.0)) {
          ++skipped_fallback;  // reference star density not positive: HLLD must fall back
          continue;
        }
        regions.push_back({fs.SL, fs.SsL, Branch::left_star});
        regions.push_back({fs.SsL, fs.SM, Branch::left_double_star});
        regions.push_back({fs.SM, fs.SsR, Branch::right_double_star});
        regions.push_back({fs.SsR, fs.SR, Branch::right_star});
      }
      for (const Region& rg : regions) {
        const double width = rg.hi - rg.lo;
        if (!(width >= kMinRegionWidth * kSpeedUnit)) {
          ++skipped_narrow;
          continue;
        }
        const double w1 = rg.lo + 0.25 * width, w2 = rg.lo + 0.75 * width;
        const auto G1 = SolveFace(Face(pr.L, pr.R, pr.bn_T, w1), Options(kind));
        const auto G2 = SolveFace(Face(pr.L, pr.R, pr.bn_T, w2), Options(kind));
        if (!G1.ok() || !G2.ok()) {
          ++bad;
          if (first_bad.empty()) first_bad = "problem #" + std::to_string(ip) + " refused";
          continue;
        }
        if (G1.value().fallback != FallbackReason::none ||
            G2.value().fallback != FallbackReason::none) {
          ++skipped_fallback;
          continue;
        }
        ++probed;
        if (G1.value().branch != rg.branch || G2.value().branch != rg.branch) {
          ++branch_bad;
          if (first_bad.empty())
            first_bad = "problem #" + std::to_string(ip) + " expected " + BranchName(rg.branch) +
                        " got " + BranchName(G1.value().branch) + "/" +
                        BranchName(G2.value().branch);
          continue;
        }
        const F7 g1 = ToF7(G1.value()), g2 = ToF7(G2.value());
        F7 U, F;
        for (int k = 0; k < 7; ++k) {
          U[k] = -(g2[k] - g1[k]) / (w2 - w1);
          F[k] = g1[k] + w1 * U[k];
        }
        double e = 0.0;
        if (kind == SolverKind::hll) {
          const F7 UL = ref::Conserved(pr.L, pr.bn_T), UR = ref::Conserved(pr.R, pr.bn_T);
          const F7 FL = ref::Flux(pr.L, pr.bn_T, 0.0), FR = ref::Flux(pr.R, pr.bn_T, 0.0);
          for (int k = 0; k < 7; ++k) {
            const double Uh = (fs.SR * UR[k] - fs.SL * UL[k] - (FR[k] - FL[k])) / (fs.SR - fs.SL);
            const double Fh = FL[k] + fs.SL * (Uh - UL[k]);
            e = std::fmax(e, std::fabs(U[k] - Uh) / cunit[k]);
            e = std::fmax(e, std::fabs(F[k] - Fh) / unit[k]);
          }
        } else {
          const double Bn = pr.bn_T;
          const double rho = U[0], u = U[1] / U[0], v1 = U[2] / U[0], v2 = U[3] / U[0];
          const double E = U[4], B1 = U[5], B2 = U[6];
          const double PK = F[1] - rho * u * u + Bn * Bn / kMu0;  // region total pressure
          const double rho_ref = (rg.branch == Branch::left_star ||
                                  rg.branch == Branch::left_double_star ||
                                  rg.branch == Branch::zero_bn_left_star)
                                     ? fs.rsL
                                     : fs.rsR;
          const double res[] = {
              (F[0] - rho * u) / unit[0],
              (F[2] - (rho * u * v1 - Bn * B1 / kMu0)) / unit[2],
              (F[3] - (rho * u * v2 - Bn * B2 / kMu0)) / unit[3],
              (F[5] - (u * B1 - Bn * v1)) / unit[5],
              (F[6] - (u * B2 - Bn * v2)) / unit[6],
              (F[4] - ((E + PK) * u - Bn * (u * Bn + v1 * B1 + v2 * B2) / kMu0)) / unit[4],
              (u - fs.SM) / kSpeedUnit,
              (PK - fs.Pstar) / kPressureUnit,
              (rho - rho_ref) / kDensityUnit};
          for (double r : res) e = std::fmax(e, std::fabs(r));
          if (!std::isfinite(e)) e = std::numeric_limits<double>::infinity();
        }
        worst = std::fmax(worst, e);
        if (!(e <= kFanTol)) {
          ++bad;
          if (first_bad.empty())
            first_bad = "problem #" + std::to_string(ip) + " region " + BranchName(rg.branch) +
                        " residual " + E3(e);
        }
      }
    }
    const std::string s = SolverName(kind);
    Report("fan_states.rankine_hugoniot[" + s + "]", bad == 0 && branch_bad == 0 && probed > 0,
           std::to_string(probed) + " regions probed over " + std::to_string(problems.size()) +
               " problems, worst residual " + E3(worst) + ", violations " + std::to_string(bad) +
               ", branch mismatches " + std::to_string(branch_bad) + " (skipped: " +
               std::to_string(skipped_narrow) + " narrow, " + std::to_string(skipped_fallback) +
               " HLL-fallback/unverified)" + (first_bad.empty() ? "" : "; first: " + first_bad),
           "<= " + E3(kFanTol) + " (flux, speed, pressure, density units); probed branch == region");
  }
}

// ---------------------------------------------------------------------------
// 5. Supersonic upwinding
// ---------------------------------------------------------------------------
bool SameFlux(const FaceFlux& a, const FaceFlux& b) {
  return a.mass == b.mass && a.momentum.x == b.momentum.x && a.momentum.y == b.momentum.y &&
         a.momentum.z == b.momentum.z && a.energy == b.energy &&
         a.induction_t1 == b.induction_t1 && a.induction_t2 == b.induction_t2;
}

void CheckUpwinding() {
  const Primitive Lr = Prim(1.0, 0.5, 5.0, 0.2, -0.1, 0.4, 0.3, 0.2);
  const Primitive Rr = Prim(0.8, 0.6, 4.6, -0.1, 0.3, 0.4, -0.2, 0.4);
  const Primitive Ll = Prim(0.8, 0.6, -4.6, -0.1, 0.3, -0.4, -0.2, 0.4);
  const Primitive Rl = Prim(1.0, 0.5, -5.0, 0.2, -0.1, -0.4, 0.3, 0.2);
  for (SolverKind kind : kKinds) {
    for (double what : {0.0, -1.0, 1.0}) {
      const double w = what * kSpeedUnit;
      {  // left exterior: S_L >= 0
        const auto r = SolveFace(Face(Lr, Rr, Lr.B.x, w), Options(kind));
        const FaceFlux phys = PhysicalFlux(Lr, Lr.B.x, w, kGamma, kMu0);
        const bool ok = r.ok() && r.value().S_left >= 0.0 &&
                        r.value().branch == Branch::left_exterior && SameFlux(r.value(), phys) &&
                        ErrUnits(ToF7(r.value()), ref::Flux(Lr, Lr.B.x, w)) <= kUpwindTol;
        Report(std::string("upwind.left_exterior[") + SolverName(kind) + ",w=" + Fmt("%g", what) +
                   "]",
               ok,
               r.ok() ? "S_L " + E3(r.value().S_left / kSpeedUnit) + " u, branch " +
                            BranchName(r.value().branch) +
                            (SameFlux(r.value(), phys) ? ", bitwise == PhysicalFlux(minus)"
                                                       : ", DIFFERS from PhysicalFlux(minus)") +
                            ", ref err " + E3(ErrUnits(ToF7(r.value()), ref::Flux(Lr, Lr.B.x, w)))
                     : r.error().Describe(),
               "S_L >= 0, left_exterior, bitwise left physical flux, ref <= " + E3(kUpwindTol));
      }
      {  // right exterior: S_R <= 0
        const auto r = SolveFace(Face(Ll, Rl, Ll.B.x, w), Options(kind));
        const FaceFlux phys = PhysicalFlux(Rl, Rl.B.x, w, kGamma, kMu0);
        const bool ok = r.ok() && r.value().S_right <= 0.0 &&
                        r.value().branch == Branch::right_exterior && SameFlux(r.value(), phys) &&
                        ErrUnits(ToF7(r.value()), ref::Flux(Rl, Rl.B.x, w)) <= kUpwindTol;
        Report(std::string("upwind.right_exterior[") + SolverName(kind) + ",w=" + Fmt("%g", what) +
                   "]",
               ok,
               r.ok() ? "S_R " + E3(r.value().S_right / kSpeedUnit) + " u, branch " +
                            BranchName(r.value().branch) +
                            (SameFlux(r.value(), phys) ? ", bitwise == PhysicalFlux(plus)"
                                                       : ", DIFFERS from PhysicalFlux(plus)") +
                            ", ref err " + E3(ErrUnits(ToF7(r.value()), ref::Flux(Rl, Rl.B.x, w)))
                     : r.error().Describe(),
               "S_R <= 0, right_exterior, bitwise right physical flux, ref <= " + E3(kUpwindTol));
      }
    }
  }
}

// ---------------------------------------------------------------------------
// 6. Mirror symmetry x -> -x
// ---------------------------------------------------------------------------
// Ideal MHD is invariant under the reflection x -> -x with v_n -> -v_n,
// v_t -> v_t and, for B, either the axial-vector rule (B_n, -B_t) or, after
// the global symmetry B -> -B, the polar rule (-B_n, B_t).  The polar rule
// is used: B_n -> -B_n, B_t unchanged.  The mirrored face problem has
//   minus' = M(plus), plus' = M(minus), B_n' = -B_n, w' = -w,
// and the flux along +x' of each transformed density is
//   G'_rho = -G_rho, G'_mn = +G_mn (two sign flips), G'_mt = -G_mt,
//   G'_E = -G_E, G'_Bt = -G_Bt  ((u-w)B_t - B_n v_t changes sign).
// Branches map left <-> right; wave speeds S_L' = -S_R, S_R' = -S_L.
Primitive Mirror(const Primitive& q) {
  Primitive m = q;
  m.v.x = -q.v.x;
  m.B.x = -q.B.x;
  return m;
}

Branch MirrorBranch(Branch b) {
  switch (b) {
    case Branch::left_exterior: return Branch::right_exterior;
    case Branch::right_exterior: return Branch::left_exterior;
    case Branch::left_star: return Branch::right_star;
    case Branch::right_star: return Branch::left_star;
    case Branch::left_double_star: return Branch::right_double_star;
    case Branch::right_double_star: return Branch::left_double_star;
    case Branch::zero_bn_left_star: return Branch::zero_bn_right_star;
    case Branch::zero_bn_right_star: return Branch::zero_bn_left_star;
    case Branch::hll_fan: return Branch::hll_fan;
    case Branch::unclassified: return Branch::unclassified;  // not used by hll/hlld
  }
  return b;
}

void CheckMirror() {
  std::vector<Problem> problems;
  for (const NamedState& a : ConsistencyStates())
    for (const NamedState& b : ConsistencyStates()) {
      Problem pr;
      pr.L = a.q;
      pr.R = b.q;
      pr.bn_T = a.q.B.x;
      pr.L.B.x = pr.R.B.x = pr.bn_T;
      pr.w = 0.3 * kSpeedUnit;
      problems.push_back(pr);
    }
  Rng g(0xA11CE5ULL);
  for (int i = 0; i < 500; ++i) problems.push_back(RandomProblem(g));
  for (SolverKind kind : kKinds) {
    double worst = 0.0, worst_speed = 0.0;
    int bad = 0, branch_bad = 0, ties = 0, mapped = 0, fallbacks = 0, first_bad = -1;
    for (std::size_t i = 0; i < problems.size(); ++i) {
      const Problem& pr = problems[i];
      const auto G = SolveFace(Face(pr.L, pr.R, pr.bn_T, pr.w), Options(kind));
      const auto H = SolveFace(Face(Mirror(pr.R), Mirror(pr.L), -pr.bn_T, -pr.w), Options(kind));
      if (G.ok() != H.ok()) {
        ++bad;
        if (first_bad < 0) first_bad = static_cast<int>(i);
        continue;
      }
      if (!G.ok()) continue;
      const F7 g7 = ToF7(G.value());
      const F7 expect = {-g7[0], g7[1], -g7[2], -g7[3], -g7[4], -g7[5], -g7[6]};
      const double e = ErrUnits(ToF7(H.value()), expect);
      const double es = std::fmax(std::fabs(H.value().S_left + G.value().S_right),
                                  std::fabs(H.value().S_right + G.value().S_left)) /
                        kSpeedUnit;
      worst = std::fmax(worst, e);
      worst_speed = std::fmax(worst_speed, es);
      if (!(e <= kMirrorTol) || !(es <= kMirrorTol) ||
          H.value().fallback != G.value().fallback) {
        ++bad;
        if (first_bad < 0) first_bad = static_cast<int>(i);
      }
      if (G.value().fallback != FallbackReason::none) ++fallbacks;
      // Branch mapping is defined only away from exact zero-speed ties (the
      // kernel resolves S == 0 to the left by convention).  S_contact is a
      // meaningful speed only for an HLLD fan without fallback (HLL and the
      // fallback path report S_contact = 0 by construction).
      const bool hlld_fan = kind == SolverKind::hlld && G.value().fallback == FallbackReason::none;
      if (G.value().S_left == 0.0 || G.value().S_right == 0.0 ||
          (hlld_fan && G.value().S_contact == 0.0)) {
        ++ties;
      } else {
        ++mapped;
        if (H.value().branch != MirrorBranch(G.value().branch)) ++branch_bad;
      }
    }
    Report(std::string("mirror.flux_and_speeds[") + SolverName(kind) + "]", bad == 0,
           "worst flux " + E3(worst) + ", worst speed " + E3(worst_speed) + " over " +
               std::to_string(problems.size()) + " problems (" + std::to_string(fallbacks) +
               " HLL fallbacks), violations " + std::to_string(bad) +
               (first_bad >= 0 ? " first #" + std::to_string(first_bad) : ""),
           "<= " + E3(kMirrorTol) + " flux/speed units, same fallback");
    Report(std::string("mirror.branch_mapping[") + SolverName(kind) + "]",
           branch_bad == 0 && mapped > 0,
           std::to_string(branch_bad) + " unmapped of " + std::to_string(mapped) +
               " checked branches (" + std::to_string(ties) + " exact zero-speed ties excluded)",
           "left<->right mapping, at least one case checked");
  }
}

// ---------------------------------------------------------------------------
// 7. Moving wall
// ---------------------------------------------------------------------------
// Exact gas-dynamic wall pressure: gas at rest (rho0, p0) on the +n side, a
// wall moving with speed w along +n.  In the wall frame this is the
// symmetric Riemann problem (u_L, u_R) = (+w, -w) whose star pressure solves
//   2 f(p) = 2 w,
//   f(p) = (p - p0) sqrt(A/(p + Bc)),  A = 2/((gamma+1) rho0),
//          Bc = (gamma-1)/(gamma+1) p0                       (p > p0, shock)
//   f(p) = 2 a0/(gamma-1) [(p/p0)^((gamma-1)/(2 gamma)) - 1] (p <= p0)
// [Toro 2009, §4.3].  w > 0: Newton on the concave increasing shock branch
// started at the acoustic estimate p0 + rho0 a0 w (left of the root, so the
// iterates increase monotonically).  w < 0: closed form p0 (1 + (gamma-1)
// w/(2 a0))^(2 gamma/(gamma-1)) (Riemann invariant u - 2a/(gamma-1)).
struct WallExact {
  bool ok = false;
  double p = 0.0;
  int iterations = 0;
  double residual = 0.0;  // max normalized RH residual (shock) or |f-w|/a0
};

WallExact ExactWallPressure(double rho0, double p0, double w) {
  const double g = kGamma;
  const double a0 = std::sqrt(g * p0 / rho0);
  WallExact out;
  if (w <= 0.0) {
    const double a1 = a0 + 0.5 * (g - 1.0) * w;
    if (!(a1 > 0.0)) return out;  // vacuum at the wall
    out.p = p0 * std::pow(a1 / a0, 2.0 * g / (g - 1.0));
    const double f = 2.0 * a0 / (g - 1.0) * (std::pow(out.p / p0, (g - 1.0) / (2.0 * g)) - 1.0);
    out.residual = std::fabs(f - w) / a0;
    out.ok = out.residual <= kOracleTol;
    return out;
  }
  const double A = 2.0 / ((g + 1.0) * rho0), Bc = (g - 1.0) / (g + 1.0) * p0;
  double p = p0 + rho0 * a0 * w;
  for (out.iterations = 1; out.iterations <= 200; ++out.iterations) {
    const double q = std::sqrt(A / (p + Bc));
    const double f = (p - p0) * q - w;
    const double df = q * (1.0 - (p - p0) / (2.0 * (p + Bc)));
    const double dp = -f / df;
    p += dp;
    if (std::fabs(dp) <= 4.0 * kEps * p) break;
  }
  out.p = p;
  // Rankine-Hugoniot check in the shock frame: shock speed s (lab, into the
  // gas at rest), post-shock density from mass conservation, then momentum
  // and total-enthalpy conservation.
  const double s = a0 * std::sqrt((g + 1.0) / (2.0 * g) * (p / p0) + (g - 1.0) / (2.0 * g));
  const double rho1 = rho0 * s / (s - w);
  const double r_mom = std::fabs((p - p0) - rho0 * s * w) / p;
  const double h0 = g * p0 / ((g - 1.0) * rho0) + 0.5 * s * s;
  const double h1 = g * p / ((g - 1.0) * rho1) + 0.5 * (s - w) * (s - w);
  const double r_en = std::fabs(h0 - h1) / h0;
  out.residual = std::fmax(r_mom, r_en);
  out.ok = out.iterations <= 200 && out.residual <= kOracleTol;
  return out;
}

void CheckMovingWall() {
  // Gas at rest: rho = 1, a = 1 (p = rho a^2/gamma = 0.6), B_t = 0.
  const double rho_hat = 1.0, p_hat = 0.6;
  const Primitive gas = Prim(rho_hat, p_hat, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
  const double a = std::sqrt(kGamma * gas.p / gas.rho);
  // Closed form of BOTH kernels for this symmetric problem (face frame
  // u_L = +w mirror, u_R = -w interior, c = c_f = max(a, vA) since B_t = 0):
  //   Davis S_R = -S_L = w + c, A_R = -A_L = rho (2w + c), S_M = 0 exactly,
  //   P* = P + rho w (c + 2w)  (HLLD, both P* evaluations), and the HLL
  //   normal momentum flux F + S_R rho w = P - Bn^2/mu0 + rho w (c + 2w).
  //   With P = p + Bn^2/(2 mu0):  p_wall = p + rho w (c_f + 2 w).
  struct FieldCase {
    const char* name;
    double bn;      // units of B*
    bool gated;     // first-order convergence gate applies (c_f == a)
  };
  const FieldCase fields[] = {{"Bn=0", 0.0, true}, {"vA=0.5a", 0.5, true}, {"vA=2a", 2.0, false}};
  const double mach[] = {1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125, 0.00390625};
  for (SolverKind kind : kKinds) {
    for (const FieldCase& fc : fields) {
      const double Bn = fc.bn * kFieldUnit;
      const double vA = std::fabs(Bn) / std::sqrt(kMu0 * gas.rho);
      const double cf = std::fmax(a, vA);
      std::vector<double> errs;
      int exact_bad = 0, closed_bad = 0, oracle_bad = 0;
      double worst_closed = 0.0, worst_same = 0.0, worst_oracle = 0.0;
      std::string table;
      for (double M : mach) {
        const double w = M * a;
        double discarded = -1.0;
        const auto r = SolveMovingWall(gas, Bn, w, Options(kind), &discarded);
        if (!r.ok()) {
          ++exact_bad;
          table += " M=" + Fmt("%g", M) + ":ERROR";
          errs.push_back(std::numeric_limits<double>::quiet_NaN());
          continue;
        }
        const FaceFlux& f = r.value();
        // (a) exact wall conditions.
        if (!(f.mass == 0.0 && f.momentum.y == 0.0 && f.momentum.z == 0.0 &&
              f.induction_t1 == 0.0 && f.induction_t2 == 0.0 && f.energy == w * f.momentum.x &&
              std::isfinite(f.momentum.x)))
          ++exact_bad;
        // (b) stress equals the solver's own face-frame normal momentum flux.
        Primitive mirror = gas;
        mirror.v.x = 2.0 * w - gas.v.x;
        const auto s = SolveFace(Face(mirror, gas, Bn, w), Options(kind));
        if (s.ok()) {
          const double Fmn = s.value().momentum.x - w * s.value().mass;
          worst_same = std::fmax(worst_same, std::fabs(f.momentum.x - Fmn) / std::fabs(Fmn));
        } else {
          worst_same = std::numeric_limits<double>::infinity();
        }
        // (c) closed form.
        const double p_wall = f.momentum.x + Bn * Bn / (2.0 * kMu0);
        const double p_closed = gas.p + gas.rho * w * (cf + 2.0 * w);
        const double ec = std::fabs(p_wall - p_closed) / p_closed;
        worst_closed = std::fmax(worst_closed, ec);
        if (!(ec <= kWallClosedFormTol)) ++closed_bad;
        // (d) exact gas Riemann wall pressure.
        const WallExact ex = ExactWallPressure(gas.rho, gas.p, w);
        worst_oracle = std::fmax(worst_oracle, ex.residual);
        if (!ex.ok) ++oracle_bad;
        const double rel = (p_wall - ex.p) / ex.p;
        const double e_over = std::fabs((p_wall - gas.p) - (ex.p - gas.p)) / (ex.p - gas.p);
        errs.push_back(e_over);
        table += " M=" + Fmt("%g", M) + ":p_w/p0=" + Fmt("%.6f", p_wall / gas.p) + ",exact=" +
                 Fmt("%.6f", ex.p / gas.p) + ",rel=" + Fmt("%+.4f", rel) +
                 ",discarded=" + E3(discarded);
        if (M == 1.0 && kind == SolverKind::hll && fc.bn == 0.0) {
          Diag("wall.hll_pressure_at_w_eq_a[Bn=0]",
               "p_wall/p0 " + Fmt("%.6f", p_wall / gas.p) + " vs exact " + Fmt("%.6f", ex.p / gas.p) +
                   ", relative difference " + Fmt("%+.4f", rel) +
                   " (closed form of HLL with Davis bounds: 1 + gamma(M c_f/a + 2M^2) = " +
                   Fmt("%.6f", p_closed / gas.p) + "; single-face value, not gated -- see "
                   "the kWallClosedFormTol comment)");
        }
      }
      const std::string tag = std::string("[") + SolverName(kind) + "," + fc.name + "]";
      Report("wall.exact_conditions" + tag, exact_bad == 0,
             std::to_string(exact_bad) + " violations over " + std::to_string(std::size(mach)) +
                 " wall speeds",
             "mass, tangential momentum, induction exactly 0; energy == w * momentum exactly");
      Report("wall.stress_equals_solver" + tag, worst_same <= kSameArithmeticTol,
             "worst relative difference " + E3(worst_same),
             "<= " + E3(kSameArithmeticTol) + " (same arithmetic)");
      Report("wall.closed_form_davis" + tag, closed_bad == 0,
             "worst relative difference " + E3(worst_closed) + " vs p0 + rho0 w (c_f + 2w)",
             "<= " + E3(kWallClosedFormTol));
      Report("wall.exact_oracle_self_check" + tag, oracle_bad == 0,
             "worst Newton/RH residual " + E3(worst_oracle), "<= " + E3(kOracleTol));
      Diag("wall.table" + tag, table);
      // First-order convergence for M <= 1/8 (indices 3..8).
      std::string orders;
      bool conv_ok = true;
      for (std::size_t i = 3; i + 1 < errs.size(); ++i) {
        const double order = std::log2(errs[i] / errs[i + 1]);
        orders += " " + Fmt("%.4f", order);
        if (!(order >= kWallMinOrder)) conv_ok = false;
      }
      const std::string measured =
          "e(M)=|dp_s-dp_x|/dp_x at M=1/8.." + Fmt("%g", mach[std::size(mach) - 1]) + ": " +
          E3(errs[3]) + ".." + E3(errs.back()) + "; observed orders" + orders;
      if (fc.gated) {
        Report("wall.first_order_convergence" + tag, conv_ok, measured,
               "every order >= " + Fmt("%.2f", kWallMinOrder));
      } else {
        Diag("wall.no_convergence_when_vA_gt_a" + tag,
             measured + " (Davis bound uses c_f = vA > a, so the acoustic term rho vA w is not "
                        "the gas value rho a w; not gated)");
      }
    }
    // Receding wall (rarefaction side, w < 0).  The approximate wall stress
    // p - rho |w| c_f turns negative for |w| >= a / gamma (Bn = 0); the
    // kernel must then refuse with Code::nonphysical and must never return a
    // tension on the wall.  Values are reported against the exact
    // rarefaction wall pressure.
    std::string table;
    int tension = 0;
    for (double M : {-0.25, -0.5, -1.0, -2.0}) {
      const double w = M * a;
      const auto r = SolveMovingWall(gas, 0.0, w, Options(kind));
      const WallExact ex = ExactWallPressure(gas.rho, gas.p, w);
      table += " M=" + Fmt("%g", M) + ":";
      if (!r.ok()) {
        table += "ERROR(" + std::string(CodeName(r.error().code)) + ")";
        if (r.error().code != Code::nonphysical) ++tension;
      } else {
        if (!(r.value().momentum.x > 0.0)) ++tension;
        table += "p_w/p0=" + Fmt("%.6f", r.value().momentum.x / gas.p) +
                 ",exact=" + (ex.ok ? Fmt("%.6f", ex.p / gas.p) : std::string("n/a")) +
                 ",fallback=" + FallbackName(r.value().fallback);
      }
    }
    Report(std::string("wall.receding_never_tension[") + SolverName(kind) + ",Bn=0]", tension == 0,
           table, "positive wall pressure or Code::nonphysical (never a returned tension)");
  }
  // Refusals.
  for (SolverKind kind : kKinds) {
    const std::string s = SolverName(kind);
    int bad = 0;
    std::string codes;
    for (int which = 0; which < 4; ++which) {
      Primitive q = gas;
      if (which == 0) q.v.y = 0.1 * kSpeedUnit;
      if (which == 1) q.v.z = -0.1 * kSpeedUnit;
      if (which == 2) q.B.y = 1e-9 * kFieldUnit;
      if (which == 3) q.B.z = -1e-9 * kFieldUnit;
      const auto r = SolveMovingWall(q, 0.0, 0.5 * a, Options(kind));
      if (r.ok() || r.error().code != Code::unsupported) ++bad;
      codes += std::string(" ") + (r.ok() ? "ok" : CodeName(r.error().code));
    }
    Report("wall.refuses_tangential_state[" + s + "]", bad == 0,
           "v_t1, v_t2, B_t1, B_t2 ->" + codes, "unsupported for each");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    bad = 0;
    codes.clear();
    for (int which = 0; which < 7; ++which) {
      Primitive q = gas;
      double Bn = 0.0, w = 0.5 * a;
      if (which == 0) w = nan;
      if (which == 1) w = inf;
      if (which == 2) Bn = nan;
      if (which == 3) q.rho = 0.0;
      if (which == 4) q.p = -gas.p;
      if (which == 5) q.p = nan;
      if (which == 6) q.v.y = nan;
      const auto r = SolveMovingWall(q, Bn, w, Options(kind));
      if (r.ok()) ++bad;
      codes += std::string(" ") + (r.ok() ? "FLUX" : CodeName(r.error().code));
    }
    Report("wall.refuses_invalid_input[" + s + "]", bad == 0,
           "w=NaN, w=inf, Bn=NaN, rho=0, p<0, p=NaN, v_t1=NaN ->" + codes,
           "an error for each (never a flux)");
  }
}

// ---------------------------------------------------------------------------
// 8. Refusal of inadmissible input
// ---------------------------------------------------------------------------
double* Field(Primitive& q, int k) {
  switch (k) {
    case 0: return &q.rho;
    case 1: return &q.p;
    case 2: return &q.v.x;
    case 3: return &q.v.y;
    case 4: return &q.v.z;
    case 5: return &q.B.x;
    case 6: return &q.B.y;
    default: return &q.B.z;
  }
}

void CheckRefusal() {
  const Primitive base = Prim(1.0, 0.6, 0.3, -0.2, 0.1, 0.8, 0.5, -0.4);
  const double Bn = base.B.x;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const char* const kField[8] = {"rho", "p", "v_n", "v_t1", "v_t2", "B_n(state)", "B_t1", "B_t2"};
  for (SolverKind kind : kKinds) {
    const std::string s = SolverName(kind);
    auto expect = [&](const std::string& name, const FaceInput& in, const SolverOptions& o,
                      Code want, int* bad, std::string* first) {
      const auto r = SolveFace(in, o);
      const bool good = !r.ok() && r.error().code == want;
      if (!good) {
        ++*bad;
        if (first->empty())
          *first = name + " -> " +
                   (r.ok() ? std::string("FLUX (finite=") + (AllFinite(ToF7(r.value())) ? "1" : "0") +
                                 ")"
                           : std::string(CodeName(r.error().code)));
      }
    };
    int bad = 0, total = 0;
    std::string first;
    for (int side = 0; side < 2; ++side)
      for (int k = 0; k < 8; ++k)
        for (double v : {nan, inf, -inf}) {
          Primitive L = base, R = base;
          *Field(side == 0 ? L : R, k) = v;
          expect(std::string(side == 0 ? "minus." : "plus.") + kField[k] + "=" + Fmt("%g", v),
                 Face(L, R, Bn, 0.0), Options(kind), Code::nonphysical, &bad, &first);
          ++total;
        }
    Report("refusal.nonfinite_state[" + s + "]", bad == 0,
           std::to_string(bad) + "/" + std::to_string(total) + " not refused" +
               (first.empty() ? "" : "; first: " + first),
           "Code::nonphysical for NaN/+inf/-inf in every field of either state");
    bad = total = 0;
    first.clear();
    for (int side = 0; side < 2; ++side) {
      for (double v : {0.0, -0.0, -1e-300, -kDensityUnit}) {
        Primitive L = base, R = base;
        (side == 0 ? L : R).rho = v;
        expect("rho=" + Fmt("%g", v), Face(L, R, Bn, 0.0), Options(kind), Code::nonphysical, &bad,
               &first);
        ++total;
      }
      for (double v : {0.0, -0.0, -1e-300, -kPressureUnit}) {
        Primitive L = base, R = base;
        (side == 0 ? L : R).p = v;
        expect("p=" + Fmt("%g", v), Face(L, R, Bn, 0.0), Options(kind), Code::nonphysical, &bad,
               &first);
        ++total;
      }
    }
    Report("refusal.nonpositive_rho_p[" + s + "]", bad == 0,
           std::to_string(bad) + "/" + std::to_string(total) + " not refused" +
               (first.empty() ? "" : "; first: " + first),
           "Code::nonphysical for rho <= 0 or p <= 0 in either state");
    bad = total = 0;
    first.clear();
    for (double v : {nan, inf, -inf}) {
      expect("Bn=" + Fmt("%g", v), Face(base, base, v, 0.0), Options(kind), Code::nonphysical, &bad,
             &first);
      expect("w=" + Fmt("%g", v), Face(base, base, Bn, v), Options(kind), Code::nonphysical, &bad,
             &first);
      total += 2;
    }
    Report("refusal.nonfinite_Bn_w[" + s + "]", bad == 0,
           std::to_string(bad) + "/" + std::to_string(total) + " not refused" +
               (first.empty() ? "" : "; first: " + first),
           "Code::nonphysical for non-finite Bn or face speed");
    bad = total = 0;
    first.clear();
    for (double gmm : {1.0, 0.5, -1.0, nan}) {
      SolverOptions o = Options(kind);
      o.gamma = gmm;
      expect("gamma=" + Fmt("%g", gmm), Face(base, base, Bn, 0.0), o, Code::invalid_input, &bad,
             &first);
      ++total;
    }
    for (double mu : {0.0, -kMu0, nan}) {
      SolverOptions o = Options(kind);
      o.mu0 = mu;
      expect("mu0=" + Fmt("%g", mu), Face(base, base, Bn, 0.0), o, Code::invalid_input, &bad,
             &first);
      ++total;
    }
    Report("refusal.invalid_options[" + s + "]", bad == 0,
           std::to_string(bad) + "/" + std::to_string(total) + " not refused" +
               (first.empty() ? "" : "; first: " + first),
           "Code::invalid_input for gamma <= 1 or NaN, mu0 <= 0 or NaN");
    // Non-finite options: any error is acceptable, a flux is not.
    bad = 0;
    std::string seen;
    for (int which = 0; which < 2; ++which) {
      SolverOptions o = Options(kind);
      (which == 0 ? o.gamma : o.mu0) = inf;
      const auto r = SolveFace(Face(base, base, Bn, 0.0), o);
      if (r.ok()) ++bad;
      seen += std::string(which == 0 ? " gamma=inf -> " : " mu0=inf -> ") +
              (r.ok() ? std::string("FLUX (finite=") + (AllFinite(ToF7(r.value())) ? "1" : "0") +
                            ")"
                      : std::string(CodeName(r.error().code)));
    }
    Report("refusal.infinite_options[" + s + "]", bad == 0, seen,
           "an error for gamma=+inf and mu0=+inf (never a flux)");
  }
}

}  // namespace

int main() {
  std::printf("test_face_kernel: SolveFace / SolveMovingWall / PhysicalFlux (HLL and HLLD)\n");
  std::printf("units: d=%.3e kg/m3 u=%.3e m/s p*=%.6e Pa B*=%.6e T mu0=%.11e gamma=%.17g\n",
              kDensityUnit, kSpeedUnit, kPressureUnit, kFieldUnit, kMu0, kGamma);
  CheckGenerator();
  CheckConsistency();
  CheckGalilean();
  CheckContacts();
  CheckRotational();
  CheckUpwinding();
  CheckMirror();
  CheckMovingWall();
  CheckFanStates();
  CheckRefusal();
  std::printf("SUMMARY test_face_kernel: PASS=%d FAIL=%d DIAG=%d\n", g_pass, g_fail, g_diag);
  return g_fail == 0 ? 0 : 1;
}
