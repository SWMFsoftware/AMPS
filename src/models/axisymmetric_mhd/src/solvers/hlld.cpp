// src/solvers/hlld.cpp -- the "hlld" face solver.
//
// HLLD [Miyoshi & Kusano 2005, JCP 208, 315], five-wave approximate Riemann
// solver for ideal MHD, with the Davis outer bounds (proposal draft 3.1, A3).
//   * Contact speed S_M and common total pressure P* from the outer waves;
//     both evaluations of P* must agree to 64 eps of their operand scale.
//   * Star states U*_K and, for Bn != 0, the rotational double-star states.
//   * Bn == 0 exactly: the rotational waves merge with the contact and the
//     two-state (S_M separated) branch is used; a small non-zero field is
//     never rounded to zero.
//   * Near-coincident denominators are classified against
//     64 * machine epsilon * (sum of magnitudes of the same-unit terms).  The
//     documented analytic limit is used for D_K = A_K (S_K - S_M) - Bn^2
//     (v*_t = v_t, b*_t = b_t; Miyoshi & Kusano 2005, Athena).
//   * Any other singular, unordered, nonphysical or non-finite intermediate
//     quantity: the HLL flux with the same bounds is returned and FLAGGED
//     (FaceFrameFlux::fallback = reason), never silently.
//
// The function HlldFan below is the code of the former riemann.cpp, moved
// unchanged (identical operations and order, hence bit-identical fluxes).
// Field units are Heaviside (b = B / sqrt(mu0)); velocities are face-frame.
#include <algorithm>
#include <cmath>
#include <limits>

#include "solvers/builtin_solvers.hpp"

namespace AMPS::MHD {
namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
// Near-coincidence classification factor (A3): a denominator is treated as
// zero when |D| <= kCoincidence * eps * (sum of magnitudes of its terms).
// 64 eps allows for the few rounding steps that form each operand.
constexpr double kCoincidence = 64.0;

// Local names of the shared face-frame helpers, so that the moved code reads
// exactly as before.
using Local = FaceFrameState;
using Vec7 = FaceFrameVector;
inline double TotalPressure(const Local& s, double bn) { return FaceFrameTotalPressure(s, bn); }
inline double Energy(const Local& s, double bn, double gamma) { return FaceFrameEnergy(s, bn, gamma); }
inline Vec7 ConservedOf(const Local& s, double bn, double gamma) { return FaceFrameConserved(s, bn, gamma); }
inline Vec7 FluxOf(const Local& s, double bn, double gamma) { return FaceFramePhysicalFlux(s, bn, gamma); }
bool AllFinite(const Vec7& a) {
  for (double x : a)
    if (!std::isfinite(x)) return false;
  return true;
}

// F_K + S (U_after - U_before): Rankine-Hugoniot flux increment across one
// wave of speed S (A3).
Vec7 Increment(const Vec7& F, double S, const Vec7& after, const Vec7& before) {
  Vec7 r;
  for (int k = 0; k < 7; ++k) r[k] = F[k] + S * (after[k] - before[k]);
  return r;
}

struct Fan {
  Vec7 flux;
  double SL, SR, SM;
  Branch branch;
  FallbackReason fallback = FallbackReason::none;
  bool degenerate = false;
  UctCoefficients uct;
};

// Linear dependence of a tangential quantity on the four tangential inputs of
// one component c: q = vL v_cL + bL b_cL + vR v_cR + bR b_cR.  Given the
// normal structure of the fan (S_L, S_R, S_M, the star densities and b_n) the
// HLLD tangential states and the induction flux are exactly linear in these
// inputs, with the same coefficients for c = t1 and c = t2.  The coefficients
// of the induction flux give the constrained-transport weights (see
// UctCoefficients in face_solver.hpp).
struct Lin4 {
  double vL = 0.0, bL = 0.0, vR = 0.0, bR = 0.0;
};
Lin4 Axpy(double a, const Lin4& x, const Lin4& y) {  // a x + y
  return {a * x.vL + y.vL, a * x.bL + y.bL, a * x.vR + y.vR, a * x.bR + y.bR};
}
Lin4 Sub(const Lin4& x, const Lin4& y) { return {x.vL - y.vL, x.bL - y.bL, x.vR - y.vR, x.bR - y.bR}; }
Lin4 Scale(double a, const Lin4& x) { return {a * x.vL, a * x.bL, a * x.vR, a * x.bR}; }

// Weights from the induction-flux coefficients `f`:
//   F[b_c] = a- (u_L b_cL - bn v_cL) + a+ (u_R b_cR - bn v_cR) - (d+ b_cR - d- b_cL)
// gives  f.vL = -a- bn, f.vR = -a+ bn, f.bL = a- u_L + d-, f.bR = a+ u_R - d+.
// With bn == 0 the velocity coefficients vanish and the weights are set by
// the side that supplies the flux (`left_side`): the three-wave limit of A4.
UctCoefficients UctFromResponse(const Lin4& f, double bn, double uL, double uR, bool left_side) {
  UctCoefficients c;
  if (bn != 0.0) {
    c.a_minus = -f.vL / bn;
    c.a_plus = -f.vR / bn;
  } else {
    c.a_minus = left_side ? 1.0 : 0.0;
    c.a_plus = left_side ? 0.0 : 1.0;
  }
  c.d_minus = f.bL - c.a_minus * uL;
  c.d_plus = c.a_plus * uR - f.bR;
  c.provided = true;
  return c;
}

// HLLD (Miyoshi & Kusano 2005).  Returns false with `reason` set when an
// intermediate state is singular/unordered/nonphysical; the caller then uses
// HLL.  All formulas follow A3 term by term.
bool HlldFan(const Local& L, const Local& R, double bn, double gamma, double SL, double SR,
             Fan& out, FallbackReason& reason) {
  out.SL = SL;
  out.SR = SR;
  const Vec7 FL = FluxOf(L, bn, gamma), FR = FluxOf(R, bn, gamma);
  if (SL >= 0.0) {
    out.flux = FL;
    out.branch = Branch::left_exterior;
    out.SM = L.u;
    out.uct = UctCoefficients{1.0, 0.0, 0.0, 0.0, true};  // upwind: the -n state alone
    return true;
  }
  if (SR <= 0.0) {
    out.flux = FR;
    out.branch = Branch::right_exterior;
    out.SM = R.u;
    out.uct = UctCoefficients{0.0, 1.0, 0.0, 0.0, true};  // upwind: the +n state alone
    return true;
  }
  const double PL = TotalPressure(L, bn), PR = TotalPressure(R, bn);
  // A_K = rho_K (S_K - u_K): signed mass flux through the outer waves.
  const double AL = L.rho * (SL - L.u);
  const double AR = R.rho * (SR - R.u);
  const double denom = AR - AL;
  if (!(std::fabs(denom) > kCoincidence * kEps * (std::fabs(AR) + std::fabs(AL)))) {
    reason = FallbackReason::singular_contact;
    return false;
  }
  // Contact (entropy-wave) speed and the common total pressure.
  const double SM = (AR * R.u - AL * L.u + PL - PR) / denom;
  const double PsL = PL + AL * (SM - L.u);
  const double PsR = PR + AR * (SM - R.u);
  const double pscale = std::fabs(PL) + std::fabs(PR) + std::fabs(AL * L.u) + std::fabs(AR * R.u) +
                        std::fabs(SM) * (std::fabs(AL) + std::fabs(AR));
  if (!(std::fabs(PsL - PsR) <= kCoincidence * kEps * pscale)) {
    reason = std::isfinite(PsL - PsR) ? FallbackReason::pressure_mismatch : FallbackReason::nonfinite;
    return false;
  }
  const double Ps = 0.5 * (PsL + PsR);
  out.SM = SM;
  if (!(SL < SM && SM < SR)) {
    reason = FallbackReason::unordered_waves;
    return false;
  }

  // Star states U*_K (one per side), A3.
  struct Star {
    double rho, v1, v2, b1, b2, E;
  };
  const auto make_star = [&](const Local& s, double S, double A, double P, Star& st,
                             bool& degenerate, double& bfac_out) -> FallbackReason {
    bfac_out = 1.0;  // b*_c = bfac b_c; 1 in the documented coincident limit
    st.rho = A / (S - SM);
    if (!(st.rho > 0.0) || !std::isfinite(st.rho)) return FallbackReason::nonpositive_star;
    const double ASSM = A * (S - SM);
    const double D = ASSM - bn * bn;
    const bool coincident = std::fabs(D) <= kCoincidence * kEps * (std::fabs(ASSM) + bn * bn);
    if (coincident) {
      // Documented analytic limit (fast and rotational waves coincide):
      // v*_t = v_t, b*_t = b_t (Miyoshi & Kusano 2005; Athena HLLD).
      st.v1 = s.v1;
      st.v2 = s.v2;
      st.b1 = s.b1;
      st.b2 = s.b2;
      degenerate = true;
    } else {
      // Tangential star state from the two tangential jump conditions across
      // S_K (per component c, with A = rho (S - u)):
      //   momentum:  A (v*_c - v_c) = bn (b_c - b*_c)
      //   induction: (S - S_M) b*_c + bn (v*_c - v_c) = (S - u) b_c.
      // Their solution is b*_c = b_c [A (S - u) - bn^2] / D (MK05 eq. 45)
      // and v*_c - v_c = -bn b_c (S_M - u) / D (MK05 eq. 44).  Near D -> 0
      // (fast and rotational waves almost coincident, but beyond the
      // coincidence threshold) both quotients are formed from small, separately
      // rounded numerators; evaluated independently they leave the momentum
      // condition violated by ~eps * scale / D.  Instead v*_c is taken from
      // the momentum condition with the computed b*_c, which is the same
      // expression in exact arithmetic (A (S - S_M) - D = bn^2 gives
      // bn (1 - bfac) / A = -bn (S_M - u) / D) but satisfies that condition
      // to rounding and the induction condition to ~eps * scale.  A never
      // vanishes: |S_K - u_K| >= c_fK > 0 for the Davis bounds.
      const double bfac = (A * (S - s.u) - bn * bn) / D;
      bfac_out = bfac;
      st.b1 = s.b1 * bfac;
      st.b2 = s.b2 * bfac;
      st.v1 = s.v1 + bn * (s.b1 - st.b1) / A;
      st.v2 = s.v2 + bn * (s.b2 - st.b2) / A;
    }
    const double E = Energy(s, bn, gamma);
    const double vb = s.u * bn + s.v1 * s.b1 + s.v2 * s.b2;
    const double vbs = SM * bn + st.v1 * st.b1 + st.v2 * st.b2;
    st.E = ((S - s.u) * E - P * s.u + Ps * SM + bn * (vb - vbs)) / (S - SM);
    // Gas pressure in the star state must be positive.
    const double pgas = Ps - 0.5 * (bn * bn + st.b1 * st.b1 + st.b2 * st.b2);
    if (!std::isfinite(st.E) || !std::isfinite(pgas)) return FallbackReason::nonfinite;
    if (!(pgas > 0.0)) return FallbackReason::nonpositive_star;
    return FallbackReason::none;
  };
  Star sL{}, sR{};
  bool degL = false, degR = false;
  double bfacL = 1.0, bfacR = 1.0;
  if ((reason = make_star(L, SL, AL, PL, sL, degL, bfacL)) != FallbackReason::none) return false;
  if ((reason = make_star(R, SR, AR, PR, sR, degR, bfacR)) != FallbackReason::none) return false;
  // Linear response of the tangential star states and star fluxes (one
  // component c; see Lin4).  These repeat, coefficient by coefficient, the
  // formulas used for the numbers above:
  //   b*_cK = bfac_K b_cK,  v*_cK = v_cK + bn (1 - bfac_K) b_cK / A_K,
  //   F*_K[b_c] = (u_K b_cK - bn v_cK) + S_K (b*_cK - b_cK).
  const Lin4 bsL{0.0, bfacL, 0.0, 0.0}, bsR{0.0, 0.0, 0.0, bfacR};
  const Lin4 vsL{1.0, bn * (1.0 - bfacL) / AL, 0.0, 0.0}, vsR{0.0, 0.0, 1.0, bn * (1.0 - bfacR) / AR};
  const Lin4 fsL{-bn, L.u + SL * (bfacL - 1.0), 0.0, 0.0}, fsR{0.0, 0.0, -bn, R.u + SR * (bfacR - 1.0)};
  out.degenerate = degL || degR;
  const Vec7 UL = ConservedOf(L, bn, gamma), UR = ConservedOf(R, bn, gamma);
  const Vec7 UsL = {sL.rho, sL.rho * SM, sL.rho * sL.v1, sL.rho * sL.v2, sL.E, sL.b1, sL.b2};
  const Vec7 UsR = {sR.rho, sR.rho * SM, sR.rho * sR.v1, sR.rho * sR.v2, sR.E, sR.b1, sR.b2};
  const Vec7 FsL = Increment(FL, SL, UsL, UL);
  const Vec7 FsR = Increment(FR, SR, UsR, UR);

  if (bn == 0.0) {
    // Exactly zero normal field: rotational waves collapse onto the contact;
    // two star states separated by S_M (A3).  A small non-zero field is
    // never rounded to zero.
    if (SM >= 0.0) {
      out.flux = FsL;
      out.branch = Branch::zero_bn_left_star;
      out.uct = UctFromResponse(fsL, bn, L.u, R.u, true);
    } else {
      out.flux = FsR;
      out.branch = Branch::zero_bn_right_star;
      out.uct = UctFromResponse(fsR, bn, L.u, R.u, false);
    }
    if (!AllFinite(out.flux)) {
      reason = FallbackReason::nonfinite;
      return false;
    }
    return true;
  }

  // Rotational (Alfven) waves and double-star states.
  const double hL = std::sqrt(sL.rho), hR = std::sqrt(sR.rho);
  const double sig = (bn > 0.0) ? 1.0 : -1.0;
  const double SsL = SM - std::fabs(bn) / hL;  // eps_L = -1
  const double SsR = SM + std::fabs(bn) / hR;  // eps_R = +1
  // Ordering S_L <= S*_L <= S_M <= S*_R <= S_R.  Allow equality to rounding
  // at the outer pair (coincident fast and Alfven waves).
  const double otol = kCoincidence * kEps * (std::fabs(SL) + std::fabs(SR) + std::fabs(SM));
  if (!(SsL >= SL - otol && SsR <= SR + otol)) {
    reason = FallbackReason::unordered_waves;
    return false;
  }
  const double hs = hL + hR;
  const double v1ss = (hL * sL.v1 + hR * sR.v1 + sig * (sR.b1 - sL.b1)) / hs;
  const double v2ss = (hL * sL.v2 + hR * sR.v2 + sig * (sR.b2 - sL.b2)) / hs;
  const double b1ss = (hL * sR.b1 + hR * sL.b1 + sig * hL * hR * (sR.v1 - sL.v1)) / hs;
  const double b2ss = (hL * sR.b2 + hR * sL.b2 + sig * hL * hR * (sR.v2 - sL.v2)) / hs;
  const double vbss = SM * bn + v1ss * b1ss + v2ss * b2ss;
  const double vbsL = SM * bn + sL.v1 * sL.b1 + sL.v2 * sL.b2;
  const double vbsR = SM * bn + sR.v1 * sR.b1 + sR.v2 * sR.b2;
  const double EssL = sL.E - hL * sig * (vbsL - vbss);  // eps_L = -1
  const double EssR = sR.E + hR * sig * (vbsR - vbss);  // eps_R = +1
  const Vec7 UssL = {sL.rho, sL.rho * SM, sL.rho * v1ss, sL.rho * v2ss, EssL, b1ss, b2ss};
  const Vec7 UssR = {sR.rho, sR.rho * SM, sR.rho * v1ss, sR.rho * v2ss, EssR, b1ss, b2ss};
  if (!AllFinite(UssL) || !AllFinite(UssR)) {
    reason = FallbackReason::nonfinite;
    return false;
  }
  // Response of the double-star field,
  //   b**_c = [hL b*_cR + hR b*_cL + sig hL hR (v*_cR - v*_cL)] / (hL + hR),
  // and of the two double-star fluxes F**_K = F*_K + S*_K (b**_c - b*_cK).
  const Lin4 bss = Scale(1.0 / hs, Axpy(hL, bsR, Axpy(hR, bsL, Scale(sig * hL * hR, Sub(vsR, vsL)))));
  if (SsL >= 0.0) {
    out.flux = FsL;
    out.branch = Branch::left_star;
    out.uct = UctFromResponse(fsL, bn, L.u, R.u, true);
  } else if (SM >= 0.0) {
    out.flux = Increment(FsL, SsL, UssL, UsL);
    out.branch = Branch::left_double_star;
    out.uct = UctFromResponse(Axpy(SsL, Sub(bss, bsL), fsL), bn, L.u, R.u, true);
  } else if (SsR >= 0.0) {
    out.flux = Increment(FsR, SsR, UssR, UsR);
    out.branch = Branch::right_double_star;
    out.uct = UctFromResponse(Axpy(SsR, Sub(bss, bsR), fsR), bn, L.u, R.u, false);
  } else {
    out.flux = FsR;
    out.branch = Branch::right_star;
    out.uct = UctFromResponse(fsR, bn, L.u, R.u, false);
  }
  if (!AllFinite(out.flux)) {
    reason = FallbackReason::nonfinite;
    return false;
  }
  return true;
}


class HlldSolver final : public FaceSolver {
 public:
  std::string Name() const override { return "hlld"; }
  std::string Description() const override {
    return "HLLD (Miyoshi & Kusano 2005) with Davis outer bounds; flagged HLL substitute when an "
           "intermediate state is singular, unordered or nonphysical";
  }
  Result<FaceFrameFlux> Solve(const FaceFrameProblem& p) const override {
    const auto b = DavisBounds(p);
    if (!b.ok()) return b.error();
    const double SL = b.value().S_left, SR = b.value().S_right;
    Fan fan{};
    FallbackReason reason = FallbackReason::none;
    if (!HlldFan(p.minus, p.plus, p.bn, p.gamma, SL, SR, fan, reason)) {
      // Documented substitute: HLL with the same outer bounds, flagged.
      FaceFrameFlux f = HllFaceFrameFlux(p, b.value());
      f.fallback = reason;
      return f;
    }
    FaceFrameFlux f;
    f.flux = fan.flux;
    f.S_left = fan.SL;
    f.S_right = fan.SR;
    f.S_contact = fan.SM;
    f.branch = fan.branch;
    f.fallback = FallbackReason::none;
    f.degenerate_limit = fan.degenerate;
    f.uct = fan.uct;
    return f;
  }
};

}  // namespace

namespace detail {
FaceSolverPtr MakeHlldSolver() { return std::make_shared<const HlldSolver>(); }
}  // namespace detail

}  // namespace AMPS::MHD
