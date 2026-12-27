// tests/test_degeneracy.cpp -- the separate HLLD degeneracy exercise of
// proposal draft 3.1, §7 ("Separate HLLD degeneracy exercise"), on planar
// faces, for BOTH built-in solvers "hll" and "hlld" (looked up by name).
//
// Physics.  For propagation parallel to B (transverse field B_t -> 0) the
// magnetosonic speeds are max(a, vA) and min(a, vA); at a = vA the fast,
// Alfven and slow speeds coincide (triple umbilic point).  The HLLD star
// denominator D_K = A_K (S_K - S_M) - B_n^2/mu0 then vanishes and the
// kernel must either use the documented analytic limit (v*_t = v_t,
// B*_t = B_t; reported through FaceFlux::degenerate_limit) or report an HLL
// fallback.  The exercise registers:
//   * a/vA in {1, 1 - 1e-6, 1 + 1e-6} ("1" means the binary64 nearest to
//     a = vA: p = rho vA^2 / gamma is not exactly representable);
//   * B_t/|B_n| in {0, 1e-8} (B_t along t1);
//   * both normal polarities B_n = +|B_n| and -|B_n|;
//   * base normal velocity u in {0, 0.25 vA} on a fixed face (w = 0);
//   (a) equal states: flux within 1e-12 flux units of the physical flux;
//   (b) weak transverse waves: the plus state differs by +-1e-6 relative
//       perturbations of v_t1, B_t1, v_t2, B_t2 or an Alfvenic (v_t2, B_t2)
//       pair.  Required: an admissible (finite) flux, a flux increment
//       bounded by a Lipschitz constant times the perturbation, positive
//       pressure and density after one conservative forward-Euler update of
//       a two-cell problem, and exact branch reporting;
//   plus the hydrodynamic limit (B = 0 exactly) and a strongly magnetized
//   positive-pressure state (beta = 2 mu0 p / B^2 = 1e-4, parallel and 45
//   degree oblique field).
//
// Exact branch reporting.  Every case prints the Branch, FallbackReason
// and degenerate_limit.  The branch is checked against an INDEPENDENT
// prediction: the Davis bounds, the HLLD contact speed S_M and the
// rotational speeds S*_K = S_M -+ |B_n|/sqrt(mu0 rho*_K) are recomputed here
// in SI from the textbook formulas (no riemann.cpp helper), and the branch
// must be the one whose fan interval contains x/t = 0 (S == 0 resolves to the
// left, S_R == 0 to the right exterior, as in A3).  A speed within
// kBranchTie of zero accepts either neighbouring branch.  An HLLD request
// answered by HLL is printed as "HLLD branch UNVERIFIED" and counted; it is
// not a failure, but that branch of HLLD is then not verified.
//
// Not covered here (printed as SKIP): the meridional replay with parallel
// faces at the pole and the equator, and the §11 constrained-transport bound
// -- both need the spherical meridional solver, which is not part of the
// planar pack.
//
// Units: d = 1e-17 kg m^-3, u = 1e6 m s^-1, p* = d u^2, B* = sqrt(mu0 p*),
// mu0 = AMPS::MHD::kMu0, gamma = 5/3; base state rho = d, |B_n| = B* (so
// vA = u).  Output lines: "PASS|FAIL|SKIP <case> | measured | criteria";
// returns 1 on any FAIL.
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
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

constexpr double kGamma = 5.0 / 3.0;
constexpr double kDensityUnit = 1e-17;
constexpr double kSpeedUnit = 1e6;
const double kPressureUnit = kDensityUnit * kSpeedUnit * kSpeedUnit;
const double kFieldUnit = std::sqrt(kMu0 * kPressureUnit);

// §7: equal states must recover the physical flux within 1e-12 of the flux
// unit.
constexpr double kEqualStateTol = 1e-12;
// Relative size of the weak transverse perturbations (§7 "weak transverse
// waves"; 1e-6 matches the a/vA offsets).
constexpr double kDelta = 1e-6;
// Lipschitz bound of the flux increment |G(U_L,U_R) - F(U_L)| <= kLipschitz *
// kDelta (flux units).  For these O(1) states the unit-scaled flux Jacobian
// and the HLL dissipation coefficient S_L S_R/(S_R - S_L) are bounded by a
// few times the largest signal speed (<= 1.25 u), so a regular flux gives
// <= ~5 kDelta.  100 leaves a 20x margin; a near-singular denominator
// D_K ~ 1e-10..1e-14 (the failure mode of this exercise) amplifies by
// >= 1e4 and is caught.
constexpr double kLipschitz = 100.0;
// Reported Davis bounds / contact speed vs the independent recomputation.
// Both are O(1) speeds evaluated with a few rounding steps (~1e-15 u).
constexpr double kSpeedTol = 1e-12;
// Speeds closer to zero than this (u units) make the branch prediction
// ambiguous: the two evaluations of S_M differ by ~1e-15 u, 100x margin.
constexpr double kBranchTie = 1e-13;
// Courant number of the two-cell forward-Euler update; any value <= 1 is
// admissible for a single interior face, 0.5 is conservative.
constexpr double kCfl = 0.5;
// Independent prediction of FaceFlux::degenerate_limit.  riemann.hpp
// documents the rule: D_K = A_K (S_K - S_M) - B_n^2/mu0 is treated as zero
// when |D_K| <= 64 eps (|A_K (S_K - S_M)| + B_n^2/mu0).  The reference
// recomputes D_K in SI with different rounding (a few eps of the scale), so
// |D_K|/scale <= kClearlyCoincident (8x inside the documented bound) must
// set the flag and |D_K|/scale >= kClearlyDistinct (16x outside) must not;
// values in between are accepted either way.
constexpr double kDocumentedCoincidence = 64.0 * std::numeric_limits<double>::epsilon();
constexpr double kClearlyCoincident = kDocumentedCoincidence / 8.0;
constexpr double kClearlyDistinct = kDocumentedCoincidence * 16.0;
// Fan-state probe (see ProbeFan): residual tolerance and minimum width of a
// probed region.  |G| <= ~5 flux units here and probes are >= 0.1 u apart,
// so differencing rounding stays <= ~1e-13; a wrong intermediate state of a
// 1e-6 wave gives residuals >= ~1e-7.
constexpr double kFanTol = 1e-10;
constexpr double kMinRegionWidth = 0.2;  // units of u

int g_pass = 0, g_fail = 0, g_skip = 0, g_cases = 0, g_fallbacks = 0, g_unverified = 0,
    g_degenerate = 0;

void Report(const std::string& name, bool ok, const std::string& measured,
            const std::string& criteria) {
  std::printf("%s %s | %s | %s\n", ok ? "PASS" : "FAIL", name.c_str(), measured.c_str(),
              criteria.c_str());
  ++(ok ? g_pass : g_fail);
}

std::string E3(double x) {
  char buf[32];
  std::snprintf(buf, sizeof buf, "%.3e", x);
  return buf;
}

using F7 = std::array<double, 7>;

F7 FluxUnits() {
  const double fm = kDensityUnit * kSpeedUnit, fp = kPressureUnit, fe = kPressureUnit * kSpeedUnit,
               fb = kFieldUnit * kSpeedUnit;
  return {fm, fp, fp, fp, fe, fb, fb};
}

F7 ToF7(const FaceFlux& f) {
  return {f.mass, f.momentum.x, f.momentum.y, f.momentum.z, f.energy, f.induction_t1,
          f.induction_t2};
}

double ErrUnits(const F7& a, const F7& b) {
  const F7 unit = FluxUnits();
  double worst = 0.0;
  for (int k = 0; k < 7; ++k) {
    const double e = std::fabs(a[k] - b[k]) / unit[k];
    if (!(e <= worst)) worst = e;  // NaN propagates as worst
  }
  return worst;
}

bool AllFinite(const F7& a) {
  for (double x : a)
    if (!std::isfinite(x)) return false;
  return true;
}

// ---------------------------------------------------------------------------
// Independent SI reference (no riemann.cpp helper is used)
// ---------------------------------------------------------------------------
namespace ref {

// Conserved densities (rho, m_n, m_t1, m_t2, E, B_t1, B_t2); B_n is fixed.
F7 Conserved(const Primitive& q, double Bn) {
  const double B2 = Bn * Bn + q.B.y * q.B.y + q.B.z * q.B.z;
  const double v2 = q.v.x * q.v.x + q.v.y * q.v.y + q.v.z * q.v.z;
  const double E = q.p / (kGamma - 1.0) + 0.5 * q.rho * v2 + B2 / (2.0 * kMu0);
  return {q.rho, q.rho * q.v.x, q.rho * q.v.y, q.rho * q.v.z, E, q.B.y, q.B.z};
}

// Inverse of Conserved; p is the residual of the energy (no floor).
Primitive FromConserved(const F7& U, double Bn) {
  Primitive q;
  q.rho = U[0];
  q.v = {U[1] / U[0], U[2] / U[0], U[3] / U[0]};
  q.B = {Bn, U[5], U[6]};
  const double v2 = q.v.x * q.v.x + q.v.y * q.v.y + q.v.z * q.v.z;
  const double B2 = Bn * Bn + U[5] * U[5] + U[6] * U[6];
  q.p = (kGamma - 1.0) * (U[4] - 0.5 * U[0] * v2 - B2 / (2.0 * kMu0));
  return q;
}

// Exact stationary-face flux F(U), SI.
F7 Flux(const Primitive& q, double Bn) {
  const double B2 = Bn * Bn + q.B.y * q.B.y + q.B.z * q.B.z;
  const double ptot = q.p + B2 / (2.0 * kMu0);
  const double v2 = q.v.x * q.v.x + q.v.y * q.v.y + q.v.z * q.v.z;
  const double E = q.p / (kGamma - 1.0) + 0.5 * q.rho * v2 + B2 / (2.0 * kMu0);
  const double vB = q.v.x * Bn + q.v.y * q.B.y + q.v.z * q.B.z;
  const double u = q.v.x;
  return {q.rho * u,
          q.rho * u * u + ptot - Bn * Bn / kMu0,
          q.rho * u * q.v.y - Bn * q.B.y / kMu0,
          q.rho * u * q.v.z - Bn * q.B.z / kMu0,
          (E + ptot) * u - Bn * vB / kMu0,
          u * q.B.y - Bn * q.v.y,
          u * q.B.z - Bn * q.v.z};
}

// Fast speed; the discriminant is written as (a^2 - vA^2)^2 + 4 a^2 vAt^2,
// a sum of non-negative terms, because at the degeneracy the textbook form
// (a^2 + vA^2)^2 - 4 a^2 vAn^2 cancels catastrophically.
double FastSpeed(const Primitive& q, double Bn) {
  const double a2 = kGamma * q.p / q.rho;
  const double vAn2 = Bn * Bn / (kMu0 * q.rho);
  const double vAt2 = (q.B.y * q.B.y + q.B.z * q.B.z) / (kMu0 * q.rho);
  const double d = a2 - vAn2 - vAt2;
  return std::sqrt(0.5 * (a2 + vAn2 + vAt2 + std::sqrt(d * d + 4.0 * a2 * vAt2)));
}

struct Fan {
  double SL, SR, SM, SsL, SsR;
  bool rotational_defined;  // S*_K computable (rho*_K > 0)
  double dL, dR;            // |D_K| / (|A_K (S_K - S_M)| + B_n^2/mu0)
  double Pstar, rsL, rsR;   // HLLD total pressure and star densities
};

// Davis bounds, HLLD contact speed (Miyoshi & Kusano 2005, eq. 38 in SI)
// and rotational speeds.
Fan Speeds(const Primitive& L, const Primitive& R, double Bn) {
  Fan f{};
  const double cL = FastSpeed(L, Bn), cR = FastSpeed(R, Bn);
  f.SL = std::fmin(L.v.x - cL, R.v.x - cR);
  f.SR = std::fmax(L.v.x + cL, R.v.x + cR);
  const double PL = L.p + (Bn * Bn + L.B.y * L.B.y + L.B.z * L.B.z) / (2.0 * kMu0);
  const double PR = R.p + (Bn * Bn + R.B.y * R.B.y + R.B.z * R.B.z) / (2.0 * kMu0);
  const double AL = L.rho * (f.SL - L.v.x), AR = R.rho * (f.SR - R.v.x);
  f.SM = (AR * R.v.x - AL * L.v.x + PL - PR) / (AR - AL);
  const double rsL = AL / (f.SL - f.SM), rsR = AR / (f.SR - f.SM);
  f.rotational_defined = rsL > 0.0 && rsR > 0.0;
  f.Pstar = PL + AL * (f.SM - L.v.x);
  f.rsL = rsL;
  f.rsR = rsR;
  f.SsL = f.SM - std::fabs(Bn) / std::sqrt(kMu0 * rsL);
  f.SsR = f.SM + std::fabs(Bn) / std::sqrt(kMu0 * rsR);
  const double bn2 = Bn * Bn / kMu0;
  const double tL = AL * (f.SL - f.SM), tR = AR * (f.SR - f.SM);
  f.dL = std::fabs(tL - bn2) / (std::fabs(tL) + bn2);
  f.dR = std::fabs(tR - bn2) / (std::fabs(tR) + bn2);
  return f;
}

}  // namespace ref

Primitive Prim(double rho, double p, double vx, double vy, double vz, double bn, double by,
               double bz) {
  Primitive q;
  q.rho = rho * kDensityUnit;
  q.p = p * kPressureUnit;
  q.v = {vx * kSpeedUnit, vy * kSpeedUnit, vz * kSpeedUnit};
  q.B = {bn * kFieldUnit, by * kFieldUnit, bz * kFieldUnit};
  return q;
}

const Branch kHllBranches[3] = {Branch::left_exterior, Branch::hll_fan, Branch::right_exterior};
const Branch kHlldBranches[6] = {Branch::left_exterior,    Branch::left_star,
                                 Branch::left_double_star, Branch::right_double_star,
                                 Branch::right_star,       Branch::right_exterior};
const Branch kZeroBnBranches[4] = {Branch::left_exterior, Branch::zero_bn_left_star,
                                   Branch::zero_bn_right_star, Branch::right_exterior};

// Accepted branch index range [lo, hi] for ordered speeds s[0..n-1]: the
// index is the number of speeds lying on the negative side of x/t = 0
// (S < 0, except the last (outer right) speed which counts when S <= 0).
// Speeds within kBranchTie of zero may count either way.
void BranchRange(const std::vector<double>& s, int* lo, int* hi) {
  *lo = *hi = 0;
  const double tie = kBranchTie * kSpeedUnit;
  for (std::size_t i = 0; i < s.size(); ++i) {
    const bool last = i + 1 == s.size();
    const bool neg = last ? s[i] <= 0.0 : s[i] < 0.0;
    const bool near = std::fabs(s[i]) <= tie;
    if (neg && !near) ++*lo;   // certainly on the negative side
    if (neg || near) ++*hi;    // possibly on the negative side
  }
}

// Admissibility of an updated state, coded here (finite, rho > 0, p > 0).
bool Positive(const Primitive& q) {
  const double x[8] = {q.rho, q.p, q.v.x, q.v.y, q.v.z, q.B.x, q.B.y, q.B.z};
  for (double v : x)
    if (!std::isfinite(v)) return false;
  return q.rho > 0.0 && q.p > 0.0;
}

// Probe every intermediate region of the fan through the public moving-face
// API: inside region K, G(w) = F_K - w U_K, so two face speeds give U_K and
// F_K.  HLLD states must have the physical flux form with u = S_M, total
// pressure P* and rho = rho*_K (Miyoshi & Kusano 2005 construction); the HLL
// state must be the HLL average.  Returns the number of probed regions,
// accumulates the worst residual and appends failure reasons to `why`.
int ProbeFan(const Primitive& L, const Primitive& R, double Bn, SolverKind kind,
             const ref::Fan& fs, double* worst, std::string* why) {
  struct Region {
    double lo, hi;
    Branch branch;
    bool left;
  };
  std::vector<Region> regions;
  if (kind == SolverKind::hll) {
    regions.push_back({fs.SL, fs.SR, Branch::hll_fan, true});
  } else if (Bn == 0.0) {
    regions.push_back({fs.SL, fs.SM, Branch::zero_bn_left_star, true});
    regions.push_back({fs.SM, fs.SR, Branch::zero_bn_right_star, false});
  } else {
    regions.push_back({fs.SL, fs.SsL, Branch::left_star, true});
    regions.push_back({fs.SsL, fs.SM, Branch::left_double_star, true});
    regions.push_back({fs.SM, fs.SsR, Branch::right_double_star, false});
    regions.push_back({fs.SsR, fs.SR, Branch::right_star, false});
  }
  const F7 unit = FluxUnits();
  const F7 cunit = {kDensityUnit, kDensityUnit * kSpeedUnit, kDensityUnit * kSpeedUnit,
                    kDensityUnit * kSpeedUnit, kPressureUnit, kFieldUnit, kFieldUnit};
  SolverOptions opt;
  opt.solver = SolverOf(kind);
  opt.gamma = kGamma;
  opt.mu0 = kMu0;
  int probed = 0;
  for (const Region& rg : regions) {
    const double width = rg.hi - rg.lo;
    if (!(width >= kMinRegionWidth * kSpeedUnit)) continue;
    const double w1 = rg.lo + 0.25 * width, w2 = rg.lo + 0.75 * width;
    FaceInput in;
    in.minus = L;
    in.plus = R;
    in.Bn_T = Bn;
    in.face_speed_m_s = w1;
    const auto G1 = SolveFace(in, opt);
    in.face_speed_m_s = w2;
    const auto G2 = SolveFace(in, opt);
    if (!G1.ok() || !G2.ok()) {
      *why += " probe refused;";
      continue;
    }
    if (G1.value().fallback != FallbackReason::none || G2.value().fallback != FallbackReason::none)
      continue;  // counted as unverified by the caller's own fallback report
    ++probed;
    if (G1.value().branch != rg.branch || G2.value().branch != rg.branch) {
      *why += std::string(" probe of ") + BranchName(rg.branch) + " returned " +
              BranchName(G1.value().branch) + "/" + BranchName(G2.value().branch) + ";";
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
      const F7 UL = ref::Conserved(L, Bn), UR = ref::Conserved(R, Bn);
      const F7 FL = ref::Flux(L, Bn), FR = ref::Flux(R, Bn);
      for (int k = 0; k < 7; ++k) {
        const double Uh = (fs.SR * UR[k] - fs.SL * UL[k] - (FR[k] - FL[k])) / (fs.SR - fs.SL);
        e = std::fmax(e, std::fabs(U[k] - Uh) / cunit[k]);
        e = std::fmax(e, std::fabs(F[k] - (FL[k] + fs.SL * (Uh - UL[k]))) / unit[k]);
      }
    } else {
      const double rho = U[0], u = U[1] / U[0], v1 = U[2] / U[0], v2 = U[3] / U[0];
      const double E = U[4], B1 = U[5], B2 = U[6];
      const double PK = F[1] - rho * u * u + Bn * Bn / kMu0;
      const double res[] = {
          (F[0] - rho * u) / unit[0],
          (F[2] - (rho * u * v1 - Bn * B1 / kMu0)) / unit[2],
          (F[3] - (rho * u * v2 - Bn * B2 / kMu0)) / unit[3],
          (F[5] - (u * B1 - Bn * v1)) / unit[5],
          (F[6] - (u * B2 - Bn * v2)) / unit[6],
          (F[4] - ((E + PK) * u - Bn * (u * Bn + v1 * B1 + v2 * B2) / kMu0)) / unit[4],
          (u - fs.SM) / kSpeedUnit,
          (PK - fs.Pstar) / kPressureUnit,
          (rho - (rg.left ? fs.rsL : fs.rsR)) / kDensityUnit};
      for (double r : res) e = std::fmax(e, std::fabs(r));
      if (!std::isfinite(e)) e = std::numeric_limits<double>::infinity();
    }
    *worst = std::fmax(*worst, e);
    if (!(e <= kFanTol))
      *why += std::string(" fan state ") + BranchName(rg.branch) + " residual " + E3(e) + ";";
  }
  return probed;
}

struct Case {
  std::string name;
  Primitive L, R;
  double bn_T = 0.0;
  bool equal = false;
};

// Run one case for one solver; prints one line and returns.
void RunCase(const Case& c, SolverKind kind) {
  ++g_cases;
  SolverOptions opt;
  opt.solver = SolverOf(kind);
  opt.gamma = kGamma;
  opt.mu0 = kMu0;
  FaceInput in;
  in.minus = c.L;
  in.plus = c.R;
  in.Bn_T = c.bn_T;
  in.face_speed_m_s = 0.0;
  const std::string name = std::string("degeneracy[") + SolverName(kind) + "," + c.name + "]";
  const auto r = SolveFace(in, opt);
  if (!r.ok()) {
    Report(name, false, "refused: " + r.error().Describe(), "an admissible flux");
    return;
  }
  const FaceFlux& f = r.value();
  const F7 G = ToF7(f);
  std::string why;  // reasons for failure
  if (!AllFinite(G)) why += " non-finite flux;";

  // Flux accuracy: equal states -> physical flux; weak waves -> Lipschitz.
  const double dev = ErrUnits(G, ref::Flux(c.L, c.bn_T));
  const double bound = c.equal ? kEqualStateTol : kLipschitz * kDelta;
  if (!(dev <= bound)) why += c.equal ? " equal-state flux error;" : " flux increment too large;";

  // Two-cell conservative forward-Euler update (zero-gradient outer faces
  // carry each cell's own physical flux).
  const double smax = std::fmax(std::fabs(f.S_left), std::fabs(f.S_right));
  const double dt_dx = kCfl / smax;  // s/m
  const F7 UL = ref::Conserved(c.L, c.bn_T), UR = ref::Conserved(c.R, c.bn_T);
  const F7 FL = ref::Flux(c.L, c.bn_T), FR = ref::Flux(c.R, c.bn_T);
  F7 UL1, UR1;
  for (int k = 0; k < 7; ++k) {
    UL1[k] = UL[k] - dt_dx * (G[k] - FL[k]);
    UR1[k] = UR[k] - dt_dx * (FR[k] - G[k]);
  }
  const Primitive qL1 = ref::FromConserved(UL1, c.bn_T), qR1 = ref::FromConserved(UR1, c.bn_T);
  const double pmin = std::fmin(qL1.p, qR1.p) / kPressureUnit;
  const double rmin = std::fmin(qL1.rho, qR1.rho) / kDensityUnit;
  if (!(Positive(qL1) && Positive(qR1))) why += " non-positive/non-finite updated state;";

  // Independent wave speeds and branch prediction.
  const ref::Fan fan = ref::Speeds(c.L, c.R, c.bn_T);
  const double serr =
      std::fmax(std::fabs(f.S_left - fan.SL), std::fabs(f.S_right - fan.SR)) / kSpeedUnit;
  if (!(serr <= kSpeedTol)) why += " Davis bounds differ;";
  const bool fallback = f.fallback != FallbackReason::none;
  const bool hlld_fan = kind == SolverKind::hlld && !fallback;
  int lo = 0, hi = 0, got = -1;
  const Branch* table = nullptr;
  int table_size = 0;
  if (!hlld_fan) {
    BranchRange({fan.SL, fan.SR}, &lo, &hi);
    table = kHllBranches;
    table_size = 3;
  } else if (c.bn_T == 0.0) {
    BranchRange({fan.SL, fan.SM, fan.SR}, &lo, &hi);
    table = kZeroBnBranches;
    table_size = 4;
  } else {
    if (!fan.rotational_defined) why += " reference rho* not positive;";
    BranchRange({fan.SL, fan.SsL, fan.SM, fan.SsR, fan.SR}, &lo, &hi);
    table = kHlldBranches;
    table_size = 6;
  }
  for (int i = 0; i < table_size; ++i)
    if (table[i] == f.branch) got = i;
  if (got < lo || got > hi) {
    why += std::string(" branch ") + BranchName(f.branch) + " not in predicted {" +
           BranchName(table[lo]) + (hi > lo ? std::string("..") + BranchName(table[hi]) : "") + "};";
  }
  double cerr = 0.0;
  if (hlld_fan && f.branch != Branch::left_exterior && f.branch != Branch::right_exterior) {
    cerr = std::fabs(f.S_contact - fan.SM) / kSpeedUnit;
    if (!(cerr <= kSpeedTol)) why += " contact speed differs;";
  }
  double fan_worst = 0.0;
  const int probes =
      (kind == SolverKind::hll || hlld_fan) ? ProbeFan(c.L, c.R, c.bn_T, kind, fan, &fan_worst, &why)
                                             : 0;
  if (kind == SolverKind::hlld && fallback) {
    ++g_fallbacks;
    ++g_unverified;
  }
  if (f.degenerate_limit) ++g_degenerate;
  // degenerate_limit: only an HLLD fan that reached the star states can use
  // the limit (exterior branches and the HLL fallback never do).
  {
    const bool fan_interior = hlld_fan && f.branch != Branch::left_exterior &&
                              f.branch != Branch::right_exterior;
    bool must = false, may = false;
    if (fan_interior) {
      must = fan.dL <= kClearlyCoincident || fan.dR <= kClearlyCoincident;
      may = must || fan.dL < kClearlyDistinct || fan.dR < kClearlyDistinct;
    }
    if (f.degenerate_limit ? !may : must)
      why += std::string(" degenerate_limit=") + (f.degenerate_limit ? "1" : "0") +
             " contradicts |D_L|,|D_R|/scale = " + E3(fan.dL) + "," + E3(fan.dR) + ";";
  }

  std::string m = std::string("branch ") + BranchName(f.branch) + ", fallback " +
                  FallbackName(f.fallback) + ", degenerate_limit " +
                  (f.degenerate_limit ? "1" : "0") + ", " +
                  (c.equal ? "flux err " : "|G-F(U_L)| ") + E3(dev) + ", speed err " +
                  E3(std::fmax(serr, cerr)) + ", updated p_min " + E3(pmin) + " p*, rho_min " +
                  E3(rmin) + " d, fan probes " + std::to_string(probes) + " (worst RH residual " +
                  E3(fan_worst) + ")";
  if (kind == SolverKind::hlld && fallback) m += " [HLLD branch UNVERIFIED]";
  if (!why.empty()) m += " ; FAILED:" + why;
  Report(name, why.empty(), m,
         std::string(c.equal ? "flux <= " + E3(kEqualStateTol) : "|G-F(U_L)| <= " + E3(bound)) +
             ", p,rho > 0 after update, branch/speeds/degenerate flag independent, fan RH <= " +
             E3(kFanTol));
}

// Weak-wave perturbations of the plus state.  Alfvenic: (v_t2, B_t2)
// perturbed together with dv = -sigma db (units u, B*; rho = 1, vA = 1).
struct Perturbation {
  const char* name;
  double dv1, db1, dv2, db2;  // multiples of kDelta (sign applied separately)
};

std::vector<Perturbation> Perturbations(double sigma, bool magnetic) {
  std::vector<Perturbation> p = {{"dv_t1", 1, 0, 0, 0}, {"dv_t2", 0, 0, 1, 0}};
  if (magnetic) {
    p.push_back({"dB_t1", 0, 1, 0, 0});
    p.push_back({"dB_t2", 0, 0, 0, 1});
    p.push_back({"alfvenic_t2", 0, 0, 1, -sigma});
  }
  return p;
}

std::string Num(const char* fmt, double x) {
  char buf[32];
  std::snprintf(buf, sizeof buf, fmt, x);
  return buf;
}

void AddFamily(std::vector<Case>& cases, const std::string& tag, const Primitive& base,
               double sigma, bool magnetic) {
  Case eq;
  eq.name = tag + ",equal";
  eq.L = eq.R = base;
  eq.bn_T = base.B.x;
  eq.equal = true;
  cases.push_back(eq);
  for (const Perturbation& pt : Perturbations(sigma, magnetic)) {
    for (double s : {+1.0, -1.0}) {
      Case c;
      c.name = tag + "," + pt.name + (s > 0 ? "+" : "-");
      c.L = c.R = base;
      c.bn_T = base.B.x;
      c.R.v.y += s * pt.dv1 * kDelta * kSpeedUnit;
      c.R.B.y += s * pt.db1 * kDelta * kFieldUnit;
      c.R.v.z += s * pt.dv2 * kDelta * kSpeedUnit;
      c.R.B.z += s * pt.db2 * kDelta * kFieldUnit;
      cases.push_back(c);
    }
  }
}

std::vector<Case> BuildCases() {
  std::vector<Case> cases;
  // Parallel family: rho = 1, |B_n| = 1 (vA = 1), a = ratio * vA.
  const struct {
    const char* name;
    double ratio;
  } kRatios[] = {{"a/vA=1", 1.0}, {"a/vA=1-1e-6", 1.0 - 1e-6}, {"a/vA=1+1e-6", 1.0 + 1e-6}};
  for (const auto& rt : kRatios)
    for (double tau : {0.0, 1e-8})
      for (double sigma : {+1.0, -1.0})
        for (double u0 : {0.0, 0.25}) {
          const double p = rt.ratio * rt.ratio / kGamma;  // a^2 = gamma p / rho
          const Primitive base = Prim(1.0, p, u0, 0.0, 0.0, sigma, tau, 0.0);
          const std::string tag = std::string(rt.name) + ",Bt/|Bn|=" + Num("%g", tau) +
                                  ",Bn" + (sigma > 0 ? "+" : "-") + ",u=" + Num("%g", u0);
          AddFamily(cases, tag, base, sigma, true);
        }
  // Hydrodynamic limit: B = 0 exactly (a = 1).
  for (double u0 : {0.0, 0.25})
    AddFamily(cases, "hydro_B=0,u=" + Num("%g", u0), Prim(1.0, 0.6, u0, 0, 0, 0, 0, 0), 1.0,
              false);
  // Strongly magnetized, beta = 2 mu0 p / B^2 = 1e-4, |B_n| = 1, B_t = tau.
  constexpr double kBeta = 1e-4;
  for (double tau : {0.0, 1.0})
    for (double sigma : {+1.0, -1.0})
      for (double u0 : {0.0, 0.25}) {
        const double p = kBeta * (1.0 + tau * tau) / 2.0;  // B*^2/(2 mu0) = p*/2
        const Primitive base = Prim(1.0, p, u0, 0.0, 0.0, sigma, tau, 0.0);
        const std::string tag = std::string("beta=1e-4,") + (tau == 0.0 ? "parallel" : "oblique45") +
                                ",Bn" + (sigma > 0 ? "+" : "-") + ",u=" + Num("%g", u0);
        AddFamily(cases, tag, base, sigma, true);
      }
  return cases;
}

}  // namespace

int main() {
  std::printf("test_degeneracy: proposal §7 separate HLLD degeneracy exercise (planar faces)\n");
  std::printf("units: d=%.3e kg/m3 u=%.3e m/s p*=%.6e Pa B*=%.6e T mu0=%.11e gamma=%.17g "
              "delta=%.1e\n",
              kDensityUnit, kSpeedUnit, kPressureUnit, kFieldUnit, kMu0, kGamma, kDelta);
  const std::vector<Case> cases = BuildCases();
  int hlld_cases = 0;
  for (SolverKind kind : {SolverKind::hll, SolverKind::hlld}) {
    for (const Case& c : cases) {
      RunCase(c, kind);
      if (kind == SolverKind::hlld) ++hlld_cases;
    }
  }
  std::printf("SKIP degeneracy.meridional_pole_equator_replay | requires the spherical meridional "
              "solver (not in the planar pack) | -\n");
  std::printf("SKIP degeneracy.ct_bound_section11 | planar 1-D faces carry no edge voltages / "
              "constrained transport | -\n");
  g_skip += 2;
  std::printf("SUMMARY test_degeneracy: cases=%d (per solver %zu) PASS=%d FAIL=%d SKIP=%d "
              "HLLD->HLL fallbacks=%d of %d HLLD cases (HLLD branch UNVERIFIED=%d) "
              "degenerate_limit used=%d\n",
              g_cases, cases.size(), g_pass, g_fail, g_skip, g_fallbacks, hlld_cases,
              g_unverified, g_degenerate);
  return g_fail == 0 ? 0 : 1;
}
