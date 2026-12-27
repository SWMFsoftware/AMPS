// amps_mhd_reference/planar_jump.hpp
//
// Independent planar ideal-MHD / gas-dynamic jump references used to score the
// planar pack of the axisymmetric MHD solver (proposal v3, Sections 9.2, 9.3,
// 10, 10A, 13 and Appendix E1).
//
// Contents
//   1. SolveFastShock      full ideal-MHD Rankine-Hugoniot fast-shock root
//   2. ComputeJumpResiduals lab-frame [F - V U] residuals of any planar jump
//   3. SuddenPistonShock   exact gas shock ahead of an impulsively started piston
//   4. LocateLeadingFront  the Section 9.3 item 3 "leading half-density jump"
//
// Conventions (all routines)
//   * SI units: rho [kg m^-3], p [Pa], v [m s^-1], B [T], mu0 [H m^-1].
//   * Planar geometry: x is the jump normal; (y, z) are tangential.
//   * Velocities are LABORATORY-frame velocities.  The shock-frame normal
//     velocity is u = v_x - V_s for a front moving with lab speed V_s.
//   * The normal field B_n = B_x is constant across a planar jump
//     (div B = 0) and is therefore passed separately from the state.
//   * Total energy density E = p/(gamma-1) + rho |v|^2/2 + |B|^2/(2 mu0).
//
// Independence: derived from the conservation laws and the specification text
// only; no code of the solver under test or of the older srcSEP planar fixture
// was read or included.

#ifndef AMPS_MHD_REFERENCE_PLANAR_JUMP_HPP
#define AMPS_MHD_REFERENCE_PLANAR_JUMP_HPP

#include <array>
#include <cstddef>
#include <vector>

#include "amps_mhd_reference/error.hpp"

namespace AMPS::MHD::Reference {

// ---------------------------------------------------------------------------
// Planar primitive state
// ---------------------------------------------------------------------------

/// Primitive planar MHD state in SI, laboratory frame.
struct PlanarPrimitiveSI {
  double rho_kg_m3 = 0.0;              ///< mass density [kg m^-3]
  double p_Pa = 0.0;                   ///< thermal pressure [Pa]
  std::array<double, 3> v_m_s{};       ///< lab velocity (v_x normal, v_y, v_z) [m s^-1]
  std::array<double, 2> Bt_T{};        ///< tangential field (B_y, B_z) [T]
};

/// Index of a conserved component in the residual arrays.  Order follows the
/// conserved vector U = (rho, rho v_x, rho v_y, rho v_z, B_y, B_z, E).
enum JumpComponent : std::size_t {
  kJumpMass = 0,
  kJumpMomentumX = 1,
  kJumpMomentumY = 2,
  kJumpMomentumZ = 3,
  kJumpInductionY = 4,
  kJumpInductionZ = 5,
  kJumpEnergy = 6,
  kJumpComponentCount = 7
};

/// Residuals R_k = [F_k(U_d) - F_k(U_u)] - V (U_d,k - U_u,k) of a planar jump.
///
/// scale_k is the largest magnitude of the four operands entering R_k
/// (|F_k(U_d)|, |F_k(U_u)|, |V U_d,k|, |V U_u,k|), i.e. the "larger flux
/// operand" screen of Section 13.  normalized_k = |R_k| / scale_k.  When every
/// operand vanishes exactly (a component that is zero by symmetry) the scale is
/// zero; the residual is then necessarily zero too and normalized_k is set to
/// 0 with symmetric_zero[k] = true (no floor is introduced).
struct JumpResiduals {
  std::array<double, kJumpComponentCount> absolute{};    ///< SI flux units
  std::array<double, kJumpComponentCount> scale{};       ///< SI flux units
  std::array<double, kJumpComponentCount> normalized{};  ///< dimensionless
  std::array<bool, kJumpComponentCount> symmetric_zero{};
  double max_normalized = 0.0;
};

/// Lab-frame jump residuals of a discontinuity moving with lab speed
/// front_speed_m_s along +x (or -x if negative) separating `upstream` and
/// `downstream`.  Evaluated in long double from the given double states.
/// Throws ReferenceError(kInvalidInput) for non-finite or non-positive
/// rho/p, gamma <= 1 or mu0 <= 0.
JumpResiduals ComputeJumpResiduals(const PlanarPrimitiveSI& upstream,
                                   const PlanarPrimitiveSI& downstream,
                                   double Bn_T, double front_speed_m_s,
                                   double gamma, double mu0_H_m);

/// Fast magnetosonic speed for propagation along x:
///   c_f^2 = (1/2) [ a^2 + v_A^2 + sqrt((a^2 + v_A^2)^2 - 4 a^2 v_An^2) ],
///   a^2 = gamma p / rho, v_A^2 = |B|^2/(mu0 rho), v_An^2 = B_n^2/(mu0 rho).
double FastMagnetosonicSpeed(const PlanarPrimitiveSI& state, double Bn_T,
                             double gamma, double mu0_H_m);

/// Normal Alfven speed |B_n| / sqrt(mu0 rho) [m s^-1].
double NormalAlfvenSpeed(double rho_kg_m3, double Bn_T, double mu0_H_m);

// ---------------------------------------------------------------------------
// 1. Ideal-MHD fast shock
// ---------------------------------------------------------------------------

/// Result of SolveFastShock.  All speeds in the "ordering" block are
/// magnitudes in the SHOCK frame (normal components).
struct FastShockSolution {
  // Inputs echoed for provenance.
  PlanarPrimitiveSI upstream;
  double Bn_T = 0.0;
  double shock_speed_m_s = 0.0;
  double gamma = 0.0;
  double mu0_H_m = 0.0;
  double bracket_lo = 0.0;
  double bracket_hi = 0.0;

  // Exact downstream state (lab frame, double rounding of the long-double root).
  PlanarPrimitiveSI downstream;
  double compression_ratio = 0.0;          ///< r = rho2/rho1 (double)
  long double compression_ratio_ld = 0.0L; ///< r in extended precision
  double root_bracket_width = 0.0;         ///< final bisection bracket width in r
  int bisection_iterations = 0;
  int scan_intervals = 0;                  ///< sign-scan subintervals used
  int scan_roots = 0;                      ///< roots seen by the scan (must be 1)

  // Rankine-Hugoniot residuals of the returned (double) states.
  JumpResiduals residuals;

  // Entropy: Delta ln(p rho^-gamma) = ln(p2/p1) - gamma ln(r)  (= Delta s / c_v).
  double entropy_jump = 0.0;
  bool entropy_increases = false;

  // Fast-shock ordering (Section 13 admission):
  //   u1 > c_f1  and  c_f2 > u2 > |v_An2|,  1 < r < (gamma+1)/(gamma-1).
  double u1_m_s = 0.0;     ///< |v1x - V_s|
  double u2_m_s = 0.0;     ///< |v2x - V_s|
  double cf1_m_s = 0.0;
  double cf2_m_s = 0.0;
  double vAn1_m_s = 0.0;
  double vAn2_m_s = 0.0;
  bool upstream_superfast = false;          ///< u1 > c_f1
  bool downstream_subfast = false;          ///< c_f2 > u2
  bool downstream_superalfvenic = false;    ///< u2 > |v_An2|
  bool compression_within_limit = false;    ///< 1 < r < (gamma+1)/(gamma-1)
  bool IsAdmissibleFastShock() const {
    return entropy_increases && upstream_superfast && downstream_subfast &&
           downstream_superalfvenic && compression_within_limit;
  }
};

/// Solve the full planar ideal-MHD Rankine-Hugoniot conditions for a shock
/// moving with lab speed shock_speed_m_s (> 0, i.e. towards +x) into the
/// `upstream` state, which lies on the +x side of the shock.
///
/// Shock-frame conservation (u = v_x - V_s, m = rho1 u1 < 0, [q] = q2 - q1):
///   mass               [rho u] = 0
///   normal momentum    [rho u^2 + p + |B_t|^2/(2 mu0)] = 0
///   tangential mom.    [rho u v_t - B_n B_t/mu0] = 0
///   tangential induct. [u B_t - B_n v_t] = 0
///   energy             [u (gamma p/(gamma-1) + rho |v|^2/2 + |B|^2/mu0)
///                       - B_n (v . B)/mu0] = 0
///   normal field       [B_n] = 0
/// For a trial compression r these give, in closed form,
///   u2 = u1/r,
///   B_t2 = B_t1 (m u1 - B_n^2/mu0)/(m u2 - B_n^2/mu0),
///   v_t2 = v_t1 + B_n (B_t2 - B_t1)/(mu0 m),
///   p2 = p1 + m (u1 - u2) + (|B_t1|^2 - |B_t2|^2)/(2 mu0),
/// and r is the root of G(r) = (energy flux)_2 - (energy flux)_1.
///
/// Root finding (long double): G is sampled on a uniform scan of the bracket
/// [compression_bracket_lo, compression_bracket_hi]; exactly ONE sign change
/// (or exact zero) is required, otherwise kNoRoot / kNonUniqueRoot is thrown.
/// The bracketed root is then bisected to the long-double resolution limit.
/// The bracket must satisfy 1 < lo < hi and must lie entirely on the fast
/// branch side of the downstream normal-Alfven singularity
/// (m u2 > B_n^2/mu0 for every r <= hi); otherwise kInvalidInput.
/// A root with p2 <= 0 throws kNonPhysicalState.  Admissibility (entropy,
/// ordering) is REPORTED, not enforced; use IsAdmissibleFastShock().
FastShockSolution SolveFastShock(const PlanarPrimitiveSI& upstream, double Bn_T,
                                 double shock_speed_m_s, double gamma,
                                 double mu0_H_m, double compression_bracket_lo,
                                 double compression_bracket_hi);

// ---------------------------------------------------------------------------
// 2. Sudden piston (gas dynamics, Section 9.2)
// ---------------------------------------------------------------------------

/// Exact solution for a planar piston started impulsively at t = 0 with
/// constant speed U > 0 into gas at rest (rho1, p1).  Shock Mach number M > 1
/// solves U/a1 = 2 (M^2 - 1)/((gamma + 1) M), a1 = sqrt(gamma p1/rho1).
struct SuddenPistonSolution {
  double gamma = 0.0;
  double rho1_kg_m3 = 0.0;
  double p1_Pa = 0.0;
  double a1_m_s = 0.0;
  double piston_speed_m_s = 0.0;  ///< U, also the downstream gas speed
  double mach = 0.0;              ///< M = V_s/a1
  double shock_speed_m_s = 0.0;   ///< V_s = M a1
  double rho2_kg_m3 = 0.0;        ///< rho1 (gamma+1) M^2/((gamma-1) M^2 + 2)
  double p2_Pa = 0.0;             ///< p1 (1 + 2 gamma (M^2-1)/(gamma+1))
  double compression = 0.0;       ///< rho2/rho1
  double pressure_ratio = 0.0;    ///< p2/p1
  /// |U/a1 - 2(M^2-1)/((gamma+1)M)| / (U/a1) evaluated at the returned M.
  double mach_equation_residual = 0.0;
  /// |rho2 (V_s - U) - rho1 V_s| / (rho1 V_s): mass-flux consistency.
  double mass_flux_residual = 0.0;
  /// |(p2 - p1) - rho1 V_s U| / (p2 - p1): momentum-flux consistency.
  double momentum_flux_residual = 0.0;

  double ShockPosition_m(double t_s) const { return shock_speed_m_s * t_s; }
  double PistonPosition_m(double t_s) const { return piston_speed_m_s * t_s; }
  /// Shock-to-piston separation (V_s - U) t [m].
  double Separation_m(double t_s) const {
    return (shock_speed_m_s - piston_speed_m_s) * t_s;
  }
  /// Work done by the piston on the gas per unit area, p2 U t [J m^-2].
  double WallWork_J_m2(double t_s) const {
    return p2_Pa * piston_speed_m_s * t_s;
  }
};

/// Closed-form root of 2 M^2 - (gamma+1)(U/a1) M - 2 = 0 (positive branch,
/// evaluated without cancellation).  Throws kInvalidInput unless gamma > 1,
/// rho1 > 0, p1 > 0 and U > 0 are finite.
SuddenPistonSolution SuddenPistonShock(double gamma, double rho1_kg_m3,
                                       double p1_Pa, double piston_speed_m_s);

// ---------------------------------------------------------------------------
// 3. Leading-front locator (Section 9.3 item 3)
// ---------------------------------------------------------------------------

/// Named parameters of LocateLeadingFront.  Every default is documented with
/// its rationale; scoring code must record the options it used.
struct FrontLocatorOptions {
  /// A cell is "compressed" when (rho - rho_amb) > detection_excess_fraction *
  /// rho_amb.  Default 0.05: far above round-off and upstream numerical noise
  /// of a captured shock, far below the >= 100 % excess of the piston and
  /// planar benchmark shocks (compressions 2.15-2.53).
  double detection_excess_fraction = 0.05;

  /// End of the shock transition: scanning downstream from the detection
  /// point, the first face whose density gradient is <= plateau_fraction times
  /// the steepest gradient seen so far (after that steepest face) ends the
  /// transition.  Default 0.1: the tail of a smooth (tanh-like) captured shock
  /// falls below 10 % of its peak gradient ~1.8 widths behind the centre.
  double plateau_fraction = 0.1;

  /// Cells skipped between the end of the transition and the fit window.
  /// Default 1, the "one-cell gap" convention of Section 13.
  std::size_t post_shock_gap_cells = 1;

  /// Number of cells in the post-shock linear least-squares window.
  /// Default 6, the six-cell one-sided fit of Section 13.
  std::size_t post_shock_window_cells = 6;

  /// Faces of the transition whose gradient is >= ambiguity_fraction times the
  /// steepest must form ONE contiguous block; two separated blocks are a
  /// double (split) front and are refused.  Default 0.5.
  double ambiguity_fraction = 0.5;

  /// The window must be linear to within this fraction of the extrapolated
  /// jump (rho_post - rho_amb): max |rho_i - fit(x_i)| <= fraction * jump.
  /// Default 0.1 tolerates post-shock oscillations of a few per cent while
  /// refusing a window contaminated by a second step.
  double window_linearity_fraction = 0.1;

  /// Minimum number of cells ahead of (at larger x than) the first compressed
  /// cell; guarantees ambient support ahead of the front.  Default 2.
  std::size_t min_upstream_cells = 2;
};

/// Diagnostic description of a located front.
struct LeadingFront {
  double position_m = 0.0;        ///< half-density crossing (the answer)
  double rho_post_kg_m3 = 0.0;    ///< post-shock density extrapolated to jump_position_m
  double rho_half_kg_m3 = 0.0;    ///< rho_amb + (rho_post - rho_amb)/2
  double jump_position_m = 0.0;   ///< midpoint of the steepest face (between centres)
  double steepest_gradient = 0.0; ///< (rho_{i-1} - rho_i)/(x_i - x_{i-1}) [kg m^-4]
  std::size_t detection_cell = 0; ///< first compressed cell scanning from large x
  std::size_t steepest_face_upstream_cell = 0;  ///< cell i of steepest face (i-1, i)
  std::size_t transition_end_cell = 0;          ///< first cell behind the transition
  std::size_t window_first_cell = 0;            ///< largest-x cell of the fit window
  std::size_t window_last_cell = 0;             ///< smallest-x cell of the fit window
  std::size_t crossing_downstream_cell = 0;     ///< cell i-1 of the crossing segment
  double window_slope_kg_m4 = 0.0;              ///< fitted d rho/dx in the window
  double window_max_deviation_fraction = 0.0;   ///< see window_linearity_fraction
  std::size_t transition_faces = 0;             ///< faces in the transition
};

/// Locate the leading half-density front of a compression propagating towards
/// +x into an ambient state of density rho_ambient (Section 9.3 item 3).
///
/// Inputs: x_centers_m strictly increasing cell centres (any spacing), rho the
/// cell densities, rho_ambient > 0.  Algorithm (indices increase with x;
/// face i lies between cells i-1 and i; g_i = (rho_{i-1} - rho_i)/(x_i - x_{i-1})):
///   1. Scan from the large-x end; the first cell with excess above the
///      detection threshold is the detection cell k.  None -> kNoFront.
///      Fewer than min_upstream_cells beyond k -> kInsufficientSupport.
///   2. Walk faces from k+1 towards small x, tracking the steepest positive
///      gradient; the transition ends at the first face after the current
///      steepest one with g <= plateau_fraction * g_max.  The steepest face
///      defines jump_position (midpoint of its two centres).
///   3. Ambiguity: faces with g >= ambiguity_fraction * g_max must be
///      contiguous, else kAmbiguousFront.
///   4. Skip post_shock_gap_cells and fit rho = a + b x by least squares over
///      post_shock_window_cells cells; rho_post = a + b * jump_position.
///      Missing cells -> kInsufficientSupport; nonlinearity beyond
///      window_linearity_fraction or jump <= 2 * detection threshold
///      -> kAmbiguousFront.
///   5. rho_half = rho_amb + (rho_post - rho_amb)/2; every window cell must
///      exceed rho_half.  On the piecewise-linear interpolant through the
///      cell centres, between the window and the large-x end, the level must
///      be crossed downward exactly once and never upward; else
///      kAmbiguousFront.  The crossing position is returned.
/// Invalid input (size mismatch, < 3 cells, non-monotone or non-finite x,
/// rho <= 0, bad options) -> kInvalidInput.
LeadingFront LocateLeadingFront(const std::vector<double>& x_centers_m,
                                const std::vector<double>& rho_kg_m3,
                                double rho_ambient_kg_m3,
                                const FrontLocatorOptions& options =
                                    FrontLocatorOptions());

}  // namespace AMPS::MHD::Reference

#endif  // AMPS_MHD_REFERENCE_PLANAR_JUMP_HPP
