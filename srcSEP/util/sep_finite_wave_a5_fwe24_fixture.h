#ifndef SEP_FWE24_COMMON_SI_FIXTURE_H
#define SEP_FWE24_COMMON_SI_FIXTURE_H
#include "sep_finite_wave_a5_reference.h"
#include <algorithm>
#include <cmath>

// R1 and F2 share the A2 proton orbit (plasma-frame p at v=2e7 m/s,
// pitch 0.4), 5 nT background and 400 km/s waves. Each branch sees the
// Lorentz-transformed wave-frame elastic orbit. F2's W and horizon T
// give rms pitch displacement sigma=0.02 on the source forward orbit.
namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5Fixture {
namespace R = A5Reference;
using R::Real;
const Real Pi = std::acos(-1.0L);
constexpr Real C = 299792458, M = 1.67262192369e-27, Q = 1.602176634e-19;
constexpr Real Mu0 = 1.256637062e-6, B = 5e-9, V = 1e6L, VA = 4e5L;
constexpr Real Weight = 4e6L;
// The un-suffixed SI literals intentionally encode binary64 before
// promotion to the independent long-double reference. These are the
// published W1 source components, shared by R1/F2 and historical W1/E1.
constexpr Real Parallel=1.3410851838722331e-20, Perpendicular=3.0728121842391393e-20;
const Real E0 = R::TotalEnergy(Parallel, Perpendicular, M, C);
const R::Orbit Plus = R::MakeOrbit(Parallel, Perpendicular, M, C, VA);
const R::Orbit Minus = R::MakeOrbit(Parallel, Perpendicular, M, C, -VA);
const Real KPlus = Q * B * Plus.gamma / Plus.waveMomentum;
const Real KMinus = Q * B * Minus.gamma / Minus.waveMomentum;

struct ChartPreparation {
  R::Chart chart;
  std::array<Real, 2> w;
  Real t;
};

inline ChartPreparation PrepareChart() {
  // A5.9 freezes each derived deck input as binary64 too:
  // k_lo=max(k*)/0.85, k_hi=20 max(k*) [1/m];
  // W_sigma=w Gamma v_A p'_sigma/8 [J];
  // T=sigma^2/[2 W_plus d_plus(zeta0)] [plasma seconds].
  const R::Chart chart{M,C,VA,B,V,Q,Mu0,Parallel,Perpendicular,
                        2.833215613829509e-08,4.816466543510165e-07};
  const std::array<Real,2> w{{1.6632312004979785e-09,1.6900484667632313e-09}};
  constexpr Real t=13.462819093372742;
  return {chart, w, t};
}

}}}}
#endif
