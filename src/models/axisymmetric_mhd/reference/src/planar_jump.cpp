// planar_jump.cpp -- independent planar ideal-MHD Rankine-Hugoniot oracle and
// the exact sudden-piston gas shock.  See planar_jump.hpp for the contracts.
//
// Precision strategy
//   All flux sums, the energy root function and the bisection are evaluated in
//   long double (x87 80-bit extended on x86-64: 64-bit significand, epsilon
//   ~1.08e-19).  The energy root function G(r) is a difference of two O(rho
//   u^3) fluxes; with ~1e-19 relative rounding its absolute noise is ~1e-17 of
//   the flux scale, which locates r to ~1e-17 relative for the O(1) slopes of
//   the benchmark, comfortably inside the 1e-12 acceptance.  The returned
//   double states are then rounded once; their residuals are recomputed from
//   those doubles so that the reported residual describes what the caller
//   actually receives.

#include "amps_mhd_reference/planar_jump.hpp"

#include <cmath>
#include <limits>
#include <sstream>
#include <string>

namespace AMPS::MHD::Reference {
namespace {

using LD = long double;

// Number of uniform subintervals of the user bracket sampled to establish that
// exactly one root of G(r) lies inside it.  2048 samples of a smooth function
// on the benchmark bracket (2.2, 2.8) resolve root separations down to
// 3e-4 in r; a pair of roots closer than one subinterval cannot be excluded by
// any finite scan and is documented as a limitation.
constexpr int kRootScanIntervals = 2048;

// Bisection cap.  Halving a bracket of width <= 1e3 down to the long-double
// spacing near r ~ O(1) (~1e-19) needs < 80 halvings; 200 guarantees that the
// loop ends by reaching the representable-midpoint limit, not this cap.
constexpr int kMaxBisectionIterations = 200;

std::string Fmt(LD v) {
  std::ostringstream os;
  os.precision(std::numeric_limits<LD>::max_digits10);
  os << v;
  return os.str();
}

bool Finite(double v) { return std::isfinite(v); }

void RequireFinitePositive(double v, const char* name, const char* where) {
  if (!Finite(v) || !(v > 0.0)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         std::string(name) + " must be finite and > 0, got " +
                             Fmt(v));
  }
}

void RequireFinite(double v, const char* name, const char* where) {
  if (!Finite(v)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         std::string(name) + " must be finite, got " + Fmt(v));
  }
}

void ValidateState(const PlanarPrimitiveSI& s, const char* label,
                   const char* where) {
  const std::string l(label);
  RequireFinitePositive(s.rho_kg_m3, (l + ".rho_kg_m3").c_str(), where);
  RequireFinitePositive(s.p_Pa, (l + ".p_Pa").c_str(), where);
  for (int k = 0; k < 3; ++k)
    RequireFinite(s.v_m_s[k], (l + ".v_m_s").c_str(), where);
  for (int k = 0; k < 2; ++k)
    RequireFinite(s.Bt_T[k], (l + ".Bt_T").c_str(), where);
}

void ValidateGasConstants(double gamma, double mu0, const char* where) {
  if (!Finite(gamma) || !(gamma > 1.0)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "gamma must be finite and > 1, got " + Fmt(gamma));
  }
  RequireFinitePositive(mu0, "mu0_H_m", where);
}

// Conserved vector U and lab-frame flux F of planar ideal MHD (x normal):
//   U = (rho, rho vx, rho vy, rho vz, By, Bz, E)
//   F = (rho vx,
//        rho vx^2 + p + (|Bt|^2 - Bn^2)/(2 mu0),        [= p + |B|^2/2mu0 - Bn^2/mu0]
//        rho vx vy - Bn By/mu0,
//        rho vx vz - Bn Bz/mu0,
//        By vx - Bn vy,
//        Bz vx - Bn vz,
//        (E + p + |B|^2/(2 mu0)) vx - Bn (v.B)/mu0)
//   E = p/(gamma-1) + rho |v|^2/2 + |B|^2/(2 mu0),  |B|^2 = Bn^2 + |Bt|^2.
struct ConservedAndFlux {
  LD U[kJumpComponentCount];
  LD F[kJumpComponentCount];
};

ConservedAndFlux EvaluateConservedAndFlux(const PlanarPrimitiveSI& s, LD Bn,
                                          LD gamma, LD mu0) {
  const LD rho = s.rho_kg_m3, p = s.p_Pa;
  const LD vx = s.v_m_s[0], vy = s.v_m_s[1], vz = s.v_m_s[2];
  const LD By = s.Bt_T[0], Bz = s.Bt_T[1];
  const LD v2 = vx * vx + vy * vy + vz * vz;
  const LD Bt2 = By * By + Bz * Bz;
  const LD B2 = Bn * Bn + Bt2;
  const LD E = p / (gamma - 1.0L) + 0.5L * rho * v2 + B2 / (2.0L * mu0);
  const LD vdotB = vx * Bn + vy * By + vz * Bz;
  ConservedAndFlux r{};
  r.U[kJumpMass] = rho;
  r.U[kJumpMomentumX] = rho * vx;
  r.U[kJumpMomentumY] = rho * vy;
  r.U[kJumpMomentumZ] = rho * vz;
  r.U[kJumpInductionY] = By;
  r.U[kJumpInductionZ] = Bz;
  r.U[kJumpEnergy] = E;
  r.F[kJumpMass] = rho * vx;
  r.F[kJumpMomentumX] = rho * vx * vx + p + (Bt2 - Bn * Bn) / (2.0L * mu0);
  r.F[kJumpMomentumY] = rho * vx * vy - Bn * By / mu0;
  r.F[kJumpMomentumZ] = rho * vx * vz - Bn * Bz / mu0;
  r.F[kJumpInductionY] = By * vx - Bn * vy;
  r.F[kJumpInductionZ] = Bz * vx - Bn * vz;
  r.F[kJumpEnergy] = (E + p + B2 / (2.0L * mu0)) * vx - Bn * vdotB / mu0;
  return r;
}

// Fast magnetosonic speed in long double.  The discriminant is written as
// (a^2 - vA^2)^2 + 4 a^2 vAt^2 (vAt = tangential Alfven speed), which equals
// (a^2 + vA^2)^2 - 4 a^2 vAn^2 identically but has no cancellation.
LD FastSpeedLD(LD rho, LD p, LD Bn, LD By, LD Bz, LD gamma, LD mu0) {
  const LD a2 = gamma * p / rho;
  const LD vAt2 = (By * By + Bz * Bz) / (mu0 * rho);
  const LD vAn2 = Bn * Bn / (mu0 * rho);
  const LD vA2 = vAt2 + vAn2;
  const LD diff = a2 - vA2;
  const LD disc = diff * diff + 4.0L * a2 * vAt2;
  return std::sqrt(0.5L * (a2 + vA2 + std::sqrt(disc)));
}

// Downstream state for a trial compression r (closed-form elimination of the
// mass, normal-momentum, tangential-momentum and tangential-induction jump
// conditions).  Velocities u are shock-frame NORMAL velocities; tangential
// velocities are frame independent for a boost along x.
struct TrialState {
  LD rho2, u2, vy2, vz2, By2, Bz2, p2;
  LD alfven_denominator;  // m u2 - Bn^2/mu0  (> 0 on the fast branch)
};

struct ShockFrameUpstream {
  LD rho1, p1, u1, vy1, vz1, By1, Bz1;
  LD Bn, gamma, mu0;
  LD m;    // rho1 u1  (< 0: mass flows towards -x through the shock)
  LD bn2;  // Bn^2/mu0 [Pa]
};

TrialState Downstream(const ShockFrameUpstream& s, LD r) {
  TrialState t{};
  t.rho2 = r * s.rho1;
  t.u2 = s.u1 / r;
  const LD den1 = s.m * s.u1 - s.bn2;
  const LD den2 = s.m * t.u2 - s.bn2;
  t.alfven_denominator = den2;
  const LD amp = den1 / den2;  // tangential field amplification
  t.By2 = amp * s.By1;
  t.Bz2 = amp * s.Bz1;
  // [rho u v_t - Bn B_t/mu0] = 0  ->  m (v_t2 - v_t1) = Bn (B_t2 - B_t1)/mu0
  t.vy2 = s.vy1 + s.Bn * (t.By2 - s.By1) / (s.mu0 * s.m);
  t.vz2 = s.vz1 + s.Bn * (t.Bz2 - s.Bz1) / (s.mu0 * s.m);
  // [rho u^2 + p + |B_t|^2/(2 mu0)] = 0 with rho u^2 = m u
  const LD bt1sq = s.By1 * s.By1 + s.Bz1 * s.Bz1;
  const LD bt2sq = t.By2 * t.By2 + t.Bz2 * t.Bz2;
  t.p2 = s.p1 + s.m * (s.u1 - t.u2) + (bt1sq - bt2sq) / (2.0L * s.mu0);
  return t;
}

// Shock-frame energy flux u (gamma p/(gamma-1) + rho |v|^2/2 + |B|^2/mu0)
// - Bn (v.B)/mu0 for normal velocity u and tangential (vy, vz).
LD ShockFrameEnergyFlux(LD rho, LD p, LD u, LD vy, LD vz, LD By, LD Bz,
                        const ShockFrameUpstream& s) {
  const LD v2 = u * u + vy * vy + vz * vz;
  const LD B2 = s.Bn * s.Bn + By * By + Bz * Bz;
  const LD vdotB = u * s.Bn + vy * By + vz * Bz;
  return u * (s.gamma * p / (s.gamma - 1.0L) + 0.5L * rho * v2 + B2 / s.mu0) -
         s.Bn * vdotB / s.mu0;
}

// Energy root function G(r) = F_E(downstream(r)) - F_E(upstream).
LD EnergyMismatch(const ShockFrameUpstream& s, LD r) {
  const TrialState t = Downstream(s, r);
  const LD f2 = ShockFrameEnergyFlux(t.rho2, t.p2, t.u2, t.vy2, t.vz2, t.By2,
                                     t.Bz2, s);
  const LD f1 = ShockFrameEnergyFlux(s.rho1, s.p1, s.u1, s.vy1, s.vz1, s.By1,
                                     s.Bz1, s);
  return f2 - f1;
}

int SignOf(LD v) { return (v > 0.0L) - (v < 0.0L); }

}  // namespace

// ---------------------------------------------------------------------------

double FastMagnetosonicSpeed(const PlanarPrimitiveSI& state, double Bn_T,
                             double gamma, double mu0_H_m) {
  static const char* kWhere = "FastMagnetosonicSpeed";
  ValidateState(state, "state", kWhere);
  RequireFinite(Bn_T, "Bn_T", kWhere);
  ValidateGasConstants(gamma, mu0_H_m, kWhere);
  return static_cast<double>(FastSpeedLD(state.rho_kg_m3, state.p_Pa, Bn_T,
                                         state.Bt_T[0], state.Bt_T[1], gamma,
                                         mu0_H_m));
}

double NormalAlfvenSpeed(double rho_kg_m3, double Bn_T, double mu0_H_m) {
  static const char* kWhere = "NormalAlfvenSpeed";
  RequireFinitePositive(rho_kg_m3, "rho_kg_m3", kWhere);
  RequireFinite(Bn_T, "Bn_T", kWhere);
  RequireFinitePositive(mu0_H_m, "mu0_H_m", kWhere);
  return static_cast<double>(std::fabs(static_cast<LD>(Bn_T)) /
                             std::sqrt(static_cast<LD>(mu0_H_m) * rho_kg_m3));
}

JumpResiduals ComputeJumpResiduals(const PlanarPrimitiveSI& upstream,
                                   const PlanarPrimitiveSI& downstream,
                                   double Bn_T, double front_speed_m_s,
                                   double gamma, double mu0_H_m) {
  static const char* kWhere = "ComputeJumpResiduals";
  ValidateState(upstream, "upstream", kWhere);
  ValidateState(downstream, "downstream", kWhere);
  RequireFinite(Bn_T, "Bn_T", kWhere);
  RequireFinite(front_speed_m_s, "front_speed_m_s", kWhere);
  ValidateGasConstants(gamma, mu0_H_m, kWhere);

  const LD V = front_speed_m_s;
  const ConservedAndFlux u =
      EvaluateConservedAndFlux(upstream, Bn_T, gamma, mu0_H_m);
  const ConservedAndFlux d =
      EvaluateConservedAndFlux(downstream, Bn_T, gamma, mu0_H_m);
  JumpResiduals out;
  for (std::size_t k = 0; k < kJumpComponentCount; ++k) {
    const LD r = (d.F[k] - u.F[k]) - V * (d.U[k] - u.U[k]);
    LD scale = std::fabs(d.F[k]);
    scale = std::fmax(scale, std::fabs(u.F[k]));
    scale = std::fmax(scale, std::fabs(V * d.U[k]));
    scale = std::fmax(scale, std::fabs(V * u.U[k]));
    out.absolute[k] = static_cast<double>(std::fabs(r));
    out.scale[k] = static_cast<double>(scale);
    if (scale > 0.0L) {
      out.normalized[k] = static_cast<double>(std::fabs(r) / scale);
      out.symmetric_zero[k] = false;
    } else {
      // Every operand is exactly zero, hence so is r: the component vanishes
      // by symmetry.  Report 0 explicitly instead of dividing by zero.
      out.normalized[k] = 0.0;
      out.symmetric_zero[k] = true;
    }
    if (out.normalized[k] > out.max_normalized)
      out.max_normalized = out.normalized[k];
  }
  return out;
}

FastShockSolution SolveFastShock(const PlanarPrimitiveSI& upstream, double Bn_T,
                                 double shock_speed_m_s, double gamma,
                                 double mu0_H_m, double compression_bracket_lo,
                                 double compression_bracket_hi) {
  static const char* kWhere = "SolveFastShock";
  ValidateState(upstream, "upstream", kWhere);
  RequireFinite(Bn_T, "Bn_T", kWhere);
  RequireFinitePositive(shock_speed_m_s, "shock_speed_m_s", kWhere);
  ValidateGasConstants(gamma, mu0_H_m, kWhere);
  RequireFinite(compression_bracket_lo, "compression_bracket_lo", kWhere);
  RequireFinite(compression_bracket_hi, "compression_bracket_hi", kWhere);
  if (!(compression_bracket_lo > 1.0) ||
      !(compression_bracket_hi > compression_bracket_lo)) {
    throw ReferenceError(
        ErrorKind::kInvalidInput, kWhere,
        "compression bracket must satisfy 1 < lo < hi; got lo=" +
            Fmt(compression_bracket_lo) + " hi=" + Fmt(compression_bracket_hi) +
            " (r = 1 is the trivial no-jump root and is excluded)");
  }

  ShockFrameUpstream s{};
  s.rho1 = upstream.rho_kg_m3;
  s.p1 = upstream.p_Pa;
  s.u1 = static_cast<LD>(upstream.v_m_s[0]) - static_cast<LD>(shock_speed_m_s);
  s.vy1 = upstream.v_m_s[1];
  s.vz1 = upstream.v_m_s[2];
  s.By1 = upstream.Bt_T[0];
  s.Bz1 = upstream.Bt_T[1];
  s.Bn = Bn_T;
  s.gamma = gamma;
  s.mu0 = mu0_H_m;
  s.m = s.rho1 * s.u1;
  s.bn2 = s.Bn * s.Bn / s.mu0;

  if (!(s.u1 < 0.0L)) {
    throw ReferenceError(
        ErrorKind::kInvalidInput, kWhere,
        "the shock (lab speed " + Fmt(shock_speed_m_s) +
            " m/s) does not overtake the upstream gas (v_x = " +
            Fmt(upstream.v_m_s[0]) + " m/s): shock-frame u1 must be < 0");
  }
  // Upstream normal flow must be super-Alfvenic (m u1 > Bn^2/mu0) for a fast
  // shock; otherwise the tangential amplification has the wrong sign.
  if (!(s.m * s.u1 - s.bn2 > 0.0L)) {
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                         "upstream normal flow is not super-Alfvenic "
                         "(rho1 u1^2 <= Bn^2/mu0); no fast shock exists");
  }
  // Fast branch requires m u2 - Bn^2/mu0 > 0 for every r in the bracket.
  // The denominator decreases with r, so checking hi suffices.  If Bn = 0
  // the singularity is absent (r_max = +inf).
  {
    const TrialState hi = Downstream(s, compression_bracket_hi);
    if (!(hi.alfven_denominator > 0.0L)) {
      const LD r_alfven = s.m * s.u1 / s.bn2;
      throw ReferenceError(
          ErrorKind::kInvalidInput, kWhere,
          "compression bracket hi=" + Fmt(compression_bracket_hi) +
              " reaches the downstream normal-Alfven singularity at r=" +
              Fmt(r_alfven) +
              "; a fast-shock bracket must lie below it (G(r) has a pole "
              "there, and a sign change across it is not a root)");
    }
  }

  // ---- Sign scan: require exactly one root in the bracket. ----
  const LD lo = compression_bracket_lo, hi = compression_bracket_hi;
  int roots = 0;
  LD bracket_a = 0.0L, bracket_b = 0.0L, Ga = 0.0L, Gb = 0.0L;
  bool exact_root = false;
  LD exact_root_value = 0.0L;
  LD r_prev = lo;
  LD G_prev = EnergyMismatch(s, lo);
  if (!std::isfinite(G_prev)) {
    throw ReferenceError(ErrorKind::kNonPhysicalState, kWhere,
                         "energy mismatch is not finite at r=" + Fmt(lo));
  }
  if (G_prev == 0.0L) {
    ++roots;
    exact_root = true;
    exact_root_value = lo;
  }
  for (int i = 1; i <= kRootScanIntervals; ++i) {
    const LD r = (i == kRootScanIntervals)
                     ? hi
                     : lo + (hi - lo) * static_cast<LD>(i) /
                                static_cast<LD>(kRootScanIntervals);
    const LD G = EnergyMismatch(s, r);
    if (!std::isfinite(G)) {
      throw ReferenceError(ErrorKind::kNonPhysicalState, kWhere,
                           "energy mismatch is not finite at r=" + Fmt(r));
    }
    if (G == 0.0L) {
      ++roots;
      exact_root = true;
      exact_root_value = r;
    } else if (G_prev != 0.0L && SignOf(G) != SignOf(G_prev)) {
      ++roots;
      bracket_a = r_prev;
      bracket_b = r;
      Ga = G_prev;
      Gb = G;
    }
    r_prev = r;
    G_prev = G;
  }
  if (roots == 0) {
    throw ReferenceError(
        ErrorKind::kNoRoot, kWhere,
        "no sign change of the energy-flux mismatch in r in [" + Fmt(lo) +
            ", " + Fmt(hi) + "] (" + std::to_string(kRootScanIntervals) +
            " scan intervals)");
  }
  if (roots > 1) {
    throw ReferenceError(
        ErrorKind::kNonUniqueRoot, kWhere,
        std::to_string(roots) +
            " roots of the energy-flux mismatch found in r in [" + Fmt(lo) +
            ", " + Fmt(hi) + "]; narrow the bracket to isolate one branch");
  }

  // ---- Bisection to the long-double resolution limit. ----
  LD root = exact_root_value;
  LD width = 0.0L;
  int iterations = 0;
  if (!exact_root) {
    LD a = bracket_a, b = bracket_b;
    bool converged = false;
    for (; iterations < kMaxBisectionIterations; ++iterations) {
      const LD mid = a + 0.5L * (b - a);
      if (!(mid > a && mid < b)) {  // no representable point strictly inside
        converged = true;
        break;
      }
      const LD Gm = EnergyMismatch(s, mid);
      if (Gm == 0.0L) {
        a = b = mid;
        Ga = Gb = 0.0L;
        converged = true;
        break;
      }
      if (SignOf(Gm) == SignOf(Ga)) {
        a = mid;
        Ga = Gm;
      } else {
        b = mid;
        Gb = Gm;
      }
    }
    if (!converged) {
      throw ReferenceError(ErrorKind::kConvergenceFailure, kWhere,
                           "bisection did not reach the long-double "
                           "resolution limit in " +
                               std::to_string(kMaxBisectionIterations) +
                               " iterations");
    }
    root = (std::fabs(Ga) <= std::fabs(Gb)) ? a : b;
    width = b - a;
  }

  const TrialState t = Downstream(s, root);
  if (!(t.p2 > 0.0L) || !std::isfinite(t.p2)) {
    throw ReferenceError(ErrorKind::kNonPhysicalState, kWhere,
                         "root r=" + Fmt(root) +
                             " gives non-positive downstream pressure p2=" +
                             Fmt(t.p2) + " Pa");
  }

  FastShockSolution out;
  out.upstream = upstream;
  out.Bn_T = Bn_T;
  out.shock_speed_m_s = shock_speed_m_s;
  out.gamma = gamma;
  out.mu0_H_m = mu0_H_m;
  out.bracket_lo = compression_bracket_lo;
  out.bracket_hi = compression_bracket_hi;
  out.compression_ratio_ld = root;
  out.compression_ratio = static_cast<double>(root);
  out.root_bracket_width = static_cast<double>(width);
  out.bisection_iterations = iterations;
  out.scan_intervals = kRootScanIntervals;
  out.scan_roots = roots;

  out.downstream.rho_kg_m3 = static_cast<double>(t.rho2);
  out.downstream.p_Pa = static_cast<double>(t.p2);
  out.downstream.v_m_s[0] =
      static_cast<double>(t.u2 + static_cast<LD>(shock_speed_m_s));  // to lab
  out.downstream.v_m_s[1] = static_cast<double>(t.vy2);
  out.downstream.v_m_s[2] = static_cast<double>(t.vz2);
  out.downstream.Bt_T[0] = static_cast<double>(t.By2);
  out.downstream.Bt_T[1] = static_cast<double>(t.Bz2);

  out.residuals = ComputeJumpResiduals(upstream, out.downstream, Bn_T,
                                       shock_speed_m_s, gamma, mu0_H_m);

  out.entropy_jump = static_cast<double>(std::log(t.p2 / s.p1) -
                                         s.gamma * std::log(root));
  out.entropy_increases = out.entropy_jump > 0.0;

  out.u1_m_s = static_cast<double>(std::fabs(s.u1));
  out.u2_m_s = static_cast<double>(std::fabs(t.u2));
  out.cf1_m_s = static_cast<double>(
      FastSpeedLD(s.rho1, s.p1, s.Bn, s.By1, s.Bz1, s.gamma, s.mu0));
  out.cf2_m_s = static_cast<double>(
      FastSpeedLD(t.rho2, t.p2, s.Bn, t.By2, t.Bz2, s.gamma, s.mu0));
  out.vAn1_m_s = static_cast<double>(std::fabs(s.Bn) / std::sqrt(s.mu0 * s.rho1));
  out.vAn2_m_s = static_cast<double>(std::fabs(s.Bn) / std::sqrt(s.mu0 * t.rho2));
  out.upstream_superfast = out.u1_m_s > out.cf1_m_s;
  out.downstream_subfast = out.cf2_m_s > out.u2_m_s;
  out.downstream_superalfvenic = out.u2_m_s > out.vAn2_m_s;
  out.compression_within_limit =
      (root > 1.0L) && (root < (s.gamma + 1.0L) / (s.gamma - 1.0L));
  return out;
}

SuddenPistonSolution SuddenPistonShock(double gamma, double rho1_kg_m3,
                                       double p1_Pa, double piston_speed_m_s) {
  static const char* kWhere = "SuddenPistonShock";
  if (!Finite(gamma) || !(gamma > 1.0)) {
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                         "gamma must be finite and > 1, got " + Fmt(gamma));
  }
  RequireFinitePositive(rho1_kg_m3, "rho1_kg_m3", kWhere);
  RequireFinitePositive(p1_Pa, "p1_Pa", kWhere);
  RequireFinitePositive(piston_speed_m_s, "piston_speed_m_s (U > 0 compresses)",
                        kWhere);

  const LD g = gamma, rho1 = rho1_kg_m3, p1 = p1_Pa, U = piston_speed_m_s;
  const LD a1 = std::sqrt(g * p1 / rho1);
  const LD q = U / a1;
  // U/a1 = 2 (M^2-1)/((g+1) M)  <=>  2 M^2 - b M - 2 = 0,  b = (g+1) U/a1.
  // Positive root M = (b + sqrt(b^2 + 16))/4 > 1 for b > 0 (sum of positive
  // terms: no cancellation).
  const LD b = (g + 1.0L) * q;
  const LD M = (b + std::sqrt(b * b + 16.0L)) / 4.0L;
  const LD M2 = M * M;
  const LD Vs = M * a1;
  const LD rho2 = rho1 * (g + 1.0L) * M2 / ((g - 1.0L) * M2 + 2.0L);
  const LD p2 = p1 * (1.0L + 2.0L * g * (M2 - 1.0L) / (g + 1.0L));

  SuddenPistonSolution out;
  out.gamma = gamma;
  out.rho1_kg_m3 = rho1_kg_m3;
  out.p1_Pa = p1_Pa;
  out.a1_m_s = static_cast<double>(a1);
  out.piston_speed_m_s = piston_speed_m_s;
  out.mach = static_cast<double>(M);
  out.shock_speed_m_s = static_cast<double>(Vs);
  out.rho2_kg_m3 = static_cast<double>(rho2);
  out.p2_Pa = static_cast<double>(p2);
  out.compression = static_cast<double>(rho2 / rho1);
  out.pressure_ratio = static_cast<double>(p2 / p1);
  out.mach_equation_residual = static_cast<double>(
      std::fabs(q - 2.0L * (M2 - 1.0L) / ((g + 1.0L) * M)) / q);
  out.mass_flux_residual =
      static_cast<double>(std::fabs(rho2 * (Vs - U) - rho1 * Vs) / (rho1 * Vs));
  out.momentum_flux_residual =
      static_cast<double>(std::fabs((p2 - p1) - rho1 * Vs * U) / (p2 - p1));
  return out;
}

}  // namespace AMPS::MHD::Reference
