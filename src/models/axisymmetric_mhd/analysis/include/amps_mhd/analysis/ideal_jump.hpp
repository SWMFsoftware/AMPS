// amps_mhd/analysis/ideal_jump.hpp
//
// The ideal-MHD jump relations in the frame of a surface normal (proposal
// section 13, "Fast-shock admission"): characteristic speeds along the
// normal, the residuals of the full jump [F_n - V_s U], the admission of a
// fast shock, and the tracker's own solver of the ideal jump roots.
// Read-only scoring operators; no solver code and no reference code is used.
// Part 2, stage B; STATUS: in progress.
//
// Frame and components.  A surface has the unit normal n; the UPSTREAM state
// lies on the side n points to, and the surface moves with the laboratory
// speed V_s along +n (V_s > 0: it overtakes the upstream plasma).  Vector
// components are (n, t, z): along n, along a tangent t in the plane of the
// problem, and along the third direction (e_phi in the meridian plane).
// Velocities are laboratory velocities.  The shock-frame normal speeds are
//   u_i = V_s - v_i.n   (i = 1 upstream, 2 downstream), positive for a shock
// that overtakes the plasma.
//
// Units SI: rho [kg m^-3], p [Pa], v [m s^-1], B [T], mu0 [H m^-1].
// Energy density E = p/(gamma - 1) + rho |v|^2/2 + |B|^2/(2 mu0).
//
// The seven jump quantities and their normal fluxes (B_n is continuous and
// is checked apart):
//   mass          U = rho          F = rho v_n
//   momentum n    U = rho v_n      F = rho v_n^2 + p + (B_t^2 + B_z^2 - B_n^2)/(2 mu0)
//   momentum t    U = rho v_t      F = rho v_n v_t - B_n B_t/mu0
//   momentum z    U = rho v_z      F = rho v_n v_z - B_n B_z/mu0
//   energy        U = E            F = (E + p + |B|^2/(2 mu0)) v_n - B_n (v.B)/mu0
//   induction t   U = B_t          F = v_n B_t - v_t B_n
//   induction z   U = B_z          F = v_n B_z - v_z B_n
// The residual of a quantity is (F - V_s U) downstream minus upstream.
//
// The 5% screen of section 13 ("relative to the larger flux operand on each
// side"; DECISIONS.md item 31, reading t as amended).  The seven quantities
// belong to four equations: mass, momentum (a vector: n, t, z), energy, and
// induction (a vector in the tangent plane: t, z).  The operands of a
// component on a side are |F| and |V_s U|.  The scale of an EQUATION on a
// side is its largest operand on that side, over the components of the
// equation.  A residual is divided by the scale of its equation on the
// upstream side and on the downstream side, and the LARGER of the two
// quotients is the normalized residual.
//
// Why a vector equation has one scale.  The tangential components vanish
// where the normal lies along an axis of symmetry and are small near it,
// while the frame of the normal is itself measured.  A rotation of the frame
// by a small angle d turns the jump of the isotropic pressure into a
// tangential momentum residual d [p]; divided by the tangential operands
// alone, which tend to zero, the quotient would be unbounded for any d.
// Section 13 foresees this ("Where a component vanishes by symmetry, require
// its exact symmetry or a separately frozen absolute bound"): the scale of
// the equation is that bound.  The quotient by the component's own operands
// is kept as a diagnostic (`normalized_component`).
//
// A component whose four operands are all exactly zero vanishes by symmetry;
// its residual must then be exactly zero.
//
// Failure behaviour: a state with rho <= 0, p <= 0 or a non-finite component
// is refused with Code::nonphysical where a Result is returned; the plain
// functions return a quiet NaN for such input.  Nothing is clamped.
#pragma once

#include <array>

#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Analysis {

// A plasma state in the frame of a normal (header).
struct JumpState {
  double rho = 0.0, p = 0.0;
  double vn = 0.0, vt = 0.0, vz = 0.0;  // laboratory velocity [m s^-1]
  double Bn = 0.0, Bt = 0.0, Bz = 0.0;  // field [T]
};

// True when rho > 0, p > 0 and every component is finite.
bool Physical(const JumpState& s);

// Fast magnetosonic speed for propagation along the normal [m s^-1]:
//   c_f^2 = [a^2 + b^2 + sqrt((a^2 + b^2)^2 - 4 a^2 b_n^2)] / 2,
// a^2 = gamma p/rho, b^2 = |B|^2/(mu0 rho), b_n^2 = B_n^2/(mu0 rho).
double FastSpeedAlongNormal(const JumpState& s, double gamma, double mu0);
// Normal Alfven speed |B_n|/sqrt(mu0 rho) [m s^-1].
double NormalAlfvenSpeed(const JumpState& s, double mu0);
// Obliquity theta_Bn = angle between B and the normal, in [0, pi/2] [rad]:
// atan2(|B_tangential|, |B_n|) (accurate near 0, unlike an arc cosine).
double Obliquity(const JumpState& s);
// Entropy function ln(p / rho^gamma).
double EntropyFunction(const JumpState& s, double gamma);

// ---------------------------------------------------------------------------
// Residuals of the full jump
// ---------------------------------------------------------------------------
enum JumpQuantity : int {
  kJumpMass = 0,
  kJumpMomentumN = 1,
  kJumpMomentumT = 2,
  kJumpMomentumZ = 3,
  kJumpEnergy = 4,
  kJumpInductionT = 5,
  kJumpInductionZ = 6,
  kJumpQuantities = 7
};
const char* JumpQuantityName(int quantity);

// Equation of a quantity: 0 mass, 1 momentum, 2 energy, 3 induction.
int JumpEquation(int quantity);

struct JumpResidual {
  std::array<double, kJumpQuantities> absolute{};          // (F - V_s U)_2 - (F - V_s U)_1, SI flux units
  std::array<double, kJumpQuantities> scale_upstream{};    // largest operand of the quantity's equation, upstream
  std::array<double, kJumpQuantities> scale_downstream{};  // the same downstream
  std::array<double, kJumpQuantities> normalized{};        // |absolute| / min(the two scales); see header
  // Diagnostic: the same with the component's own operands max(|F|, |V_s U|).
  std::array<double, kJumpQuantities> component_scale_upstream{}, component_scale_downstream{};
  std::array<double, kJumpQuantities> normalized_component{};
  std::array<bool, kJumpQuantities> vanishes_by_symmetry{};  // all four operands of the component exactly zero
  // Largest normalized residual and its quantity.
  double worst = 0.0;
  int worst_quantity = 0;
  // Largest quotient by the component's own operands (diagnostic) and its quantity.
  double worst_component = 0.0;
  int worst_component_quantity = 0;
  // A second laboratory-frame quotient: the residual over the LARGER of the
  // two side scales, that is over the largest operand of the equation on
  // either side.  This is the normalisation of the reference package
  // (reference/planar_jump.hpp, "the largest of its four operands").
  std::array<double, kJumpQuantities> normalized_either_side{};
  double worst_either_side = 0.0;
  int worst_either_side_quantity = 0;
  // True when every quantity that vanishes by symmetry has an exactly zero residual.
  bool symmetric_exact = true;
  // Continuity of the normal field: |B_n2 - B_n1| over the smaller of the two
  // field strengths |B_1|, |B_2| (0 when both fields vanish).
  double normal_field = 0.0;
};
JumpResidual ComputeJumpResidual(const JumpState& upstream, const JumpState& downstream, double shock_speed_m_s, double gamma,
                                 double mu0);

// The same jump in the frame that moves with the surface.  This library
// judges none of the quotients.  The rows track.jump.conservation and
// track.fault.* judge THIS one against 5% since the owner's decision of
// 21 December 2026 (DECISIONS.md item 33); until then they judged
// JumpResidual::worst.  With u = v_n - V_s on each side the fluxes are
//   mass          rho u
//   momentum n    rho u^2 + p + (B_t^2 + B_z^2 - B_n^2)/(2 mu0)
//   momentum t,z  rho u v_t - B_n B_t/mu0            (and z)
//   energy        (E' + p + |B|^2/(2 mu0)) u - B_n (u B_n + v_t B_t + v_z B_z)/mu0,
//                 E' = p/(gamma-1) + rho (u^2 + v_t^2 + v_z^2)/2 + |B|^2/(2 mu0)
//   induction t,z u B_t - v_t B_n                    (and z)
// and the jump condition is F'_2 - F'_1 = 0: each equation has two operands,
// the flux on each side.  The scale of an equation is its largest flux over
// its components and over the two sides.  The quotient does not depend on
// the laboratory frame.  This is the form of the older radial screen that
// section 13 retains ("at most 5% relative to the larger flux operand", in
// the frame of the shock).
struct FrameResidual {
  std::array<double, kJumpQuantities> absolute{};    // F'_2 - F'_1
  std::array<double, kJumpQuantities> scale{};       // largest flux of the equation, either side
  std::array<double, kJumpQuantities> normalized{};  // |absolute| / scale
  double worst = 0.0;
  int worst_quantity = 0;
};
FrameResidual ComputeFrameResidual(const JumpState& upstream, const JumpState& downstream, double shock_speed_m_s, double gamma,
                                   double mu0);

// Speed at which the mass jump alone would move the surface [m s^-1]:
//   (rho_2 v_n2 - rho_1 v_n1) / (rho_2 - rho_1); NaN when the densities are equal.
double MassJumpSpeed(const JumpState& upstream, const JumpState& downstream);

// ---------------------------------------------------------------------------
// Admission of a fast shock
// ---------------------------------------------------------------------------
// The inequalities of section 13, in the order they are listed there:
//   u_1 > c_f1;  c_f2 > u_2;  u_2 > |v_An,2|;  1 < rho_2/rho_1 < (gamma+1)/(gamma-1);
//   Delta ln(p/rho^gamma) > 0.
// "Treat characteristic equality, switch-on limits and unresolved intervals
// separately": a speed pair that is equal within `equality_tolerance`
// (relative) is characteristic equality; an upstream tangential field below
// `equality_tolerance` of the upstream field strength together with a
// downstream tangential field above that fraction of the downstream field
// strength is the switch-on limit.  Both are classes of their own, reported
// before any inequality.
enum class ShockClass {
  fast_shock,                    // every inequality holds strictly
  upstream_not_superfast,        // u_1 > c_f1 fails
  downstream_not_subfast,        // c_f2 > u_2 fails
  downstream_not_superalfvenic,  // u_2 > |v_An,2| fails
  compression_out_of_range,      // 1 < rho_2/rho_1 < (gamma+1)/(gamma-1) fails
  entropy_not_increasing,        // Delta ln(p/rho^gamma) > 0 fails
  characteristic_equality,       // a limiting case: two speeds coincide
  switch_on_limit,               // a limiting case: tangential field appears from none
  nonphysical_state              // a state with rho <= 0, p <= 0 or a non-finite value
};
const char* ShockClassName(ShockClass c);

struct Admission {
  ShockClass shock_class = ShockClass::nonphysical_state;
  // The five inequalities, each evaluated strictly.
  bool upstream_superfast = false, downstream_subfast = false, downstream_superalfvenic = false;
  bool compression_in_range = false, entropy_increases = false;
  // Limiting cases.
  bool characteristic_equality = false, switch_on = false;
  // The numbers behind them [m s^-1 unless stated].
  double u1 = 0.0, u2 = 0.0, fast1 = 0.0, fast2 = 0.0, alfven_n1 = 0.0, alfven_n2 = 0.0;
  double compression = 0.0;      // rho_2 / rho_1
  double compression_limit = 0.0;  // (gamma + 1)/(gamma - 1)
  double entropy_jump = 0.0;     // Delta ln(p/rho^gamma)
};
Admission ClassifyFastShock(const JumpState& upstream, const JumpState& downstream, double shock_speed_m_s, double gamma,
                            double mu0, double equality_tolerance);

// ---------------------------------------------------------------------------
// Ideal jump roots
// ---------------------------------------------------------------------------
// The downstream state of the ideal fast shock that moves with V_s into the
// given upstream state.  With m = rho_1 u_1 the mass flux, X = rho_2/rho_1
// the compression and M^2 = mu0 rho_1 u_1^2 / B_n^2:
//   u_2 = u_1/X,
//   B_tan,2 = B_tan,1 X (M^2 - 1)/(M^2 - X)        (B_n = 0: B_tan,2 = X B_tan,1),
//   v_tan,2 = v_tan,1 - B_n (B_tan,2 - B_tan,1)/(mu0 m),
//   p_2 = p_1 + m u_1 (1 - 1/X) + (|B_tan,1|^2 - |B_tan,2|^2)/(2 mu0),
// and X is the root of the energy condition in 1 < X < min((gamma+1)/
// (gamma-1), M^2), the fast branch (the tangential field grows).  The trivial
// root X = 1 is divided out.  The root is bracketed by a scan and refined by
// bisection to rounding.
//
// It is the tracker's own solver; the tests compare it with the independent
// roots of the reference package.  "Never replace the simulated downstream
// plasma with a jump reconstruction" (section 13): callers report it beside
// a measured state and do not substitute it.
struct JumpRoot {
  JumpState downstream;
  double compression = 0.0;                    // X
  double bracket_lo = 0.0, bracket_hi = 0.0;   // search interval of X
  int iterations = 0;                          // bisection steps
};
// Code::nonphysical for an unphysical upstream state; Code::invalid_input when
// the surface does not overtake the upstream plasma (u_1 <= 0) or gamma <= 1
// or mu0 <= 0; Code::singular when the scan finds no root or more than one
// (no fast shock exists for this speed, or the branch is not unique).
Result<JumpRoot> SolveFastJump(const JumpState& upstream, double shock_speed_m_s, double gamma, double mu0);

}  // namespace AMPS::MHD::Analysis
