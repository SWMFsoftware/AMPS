// amps_mhd_reference_cylindrical/linear_ring.hpp
//
// Small-amplitude (linear) solution of the magnetic-ring problem by a
// Hankel-Fourier transform: an analytic solution, evaluated by quadrature,
// that is independent of the finite-volume solver and is used to verify it
// end to end (initial data, equations, geometric terms, magnetic pressure and
// tension, bin integrals and flank transport).
//
// Linearised ideal MHD about the uniform state (rho0, p0, B0 e_z) at rest,
// with the initial data  delta p = A p0 g(R, z),  delta rho = 0, v = 0,
// delta B = 0,  g = exp(-[(R - R_c)^2 + (z - z_c)^2] / (2 sigma^2)).
//
// With z' = z - z_c and the transform pair
//   f(R, z) = int_0^inf k dk int_0^inf (dkappa/pi) F(k, kappa) J0(k R) cos(kappa z'),
//   F(k, kappa) = int_0^inf R dR int dz f J0(k R) cos(kappa z'),
// the transform of g factorises, G = G_R(k) G_z(kappa),
//   G_R(k) = int exp(-(R - R_c)^2/(2 sigma^2)) J0(k R) R dR   (by quadrature),
//   G_z(kappa) = sigma sqrt(2 pi) exp(-sigma^2 kappa^2 / 2).
// Each (k, kappa) component is a superposition of the fast and the slow
// standing eigenmode of BesselModeField (analytic_fields.hpp).  In terms of
// the displacement amplitudes X (radial, with J1 cos) and Y = kappa Z
// (axial, Z with J0 sin), per unit of A G:
//   y0 = -1/gamma                                  (Y at t = 0; X(0) = 0)
//   a_ = a^2 k^2 + vA^2 (k^2 + kappa^2), b_ = a^2 k kappa, c_ = a^2 kappa^2,
//   D  = sqrt((a_ - c_)^2 + 4 b_^2),
//   wf^2 = (a_ + c_ + D)/2,  ws^2 = (a_ c_ - b_^2)/wf^2,
//   X(t) = y0 (a^2 k / D) (cos wf t - cos ws t),
//   Y(t) = y0 [ (D - a_ + c_)/(2D) cos wf t + (D + a_ - c_)/(2D) cos ws t ],
// and
//   delta p   = -gamma p0 (k X + Y)        J0 cos
//   delta rho = -rho0 (k X + Y - y0)       J0 cos   (entropy part stays)
//   delta B_z = -B0 k X                    J0 cos
//   delta B_R = -B0 kappa X                J1 sin
//   rho0 v_R  =  rho0 dX/dt                J1 cos
//   rho0 v_z  =  rho0 (dY/dt)/kappa        J0 sin
//   delta E   =  delta p/(gamma-1) + B0 delta B_z/mu0     (first order)
//   xi_R      =  X                         J1 cos
// (derivation in README.md, "Linear solution").  The first-order energy flux
// is (E0 + P_t0) v_R, so the time-integrated flank energy is (E0 + P_t0) times
// the integral of the displacement xi_R(t) over the flank; the first-order
// z-momentum flux is odd in z' and integrates to zero.
//
// The result is the derivative of every output with respect to the amplitude
// A at A = 0 (the "linear response").

#ifndef AMPS_MHD_REFERENCE_CYLINDRICAL_LINEAR_RING_HPP
#define AMPS_MHD_REFERENCE_CYLINDRICAL_LINEAR_RING_HPP

#include <array>
#include <vector>

#include "amps_mhd_reference_cylindrical/ring_problem.hpp"

namespace AMPS::MHD::Reference::Cylindrical {

/// Quadrature controls of the spectral evaluation.  The defaults give a
/// relative accuracy of about 1e-10 for the magnetic-ring-1 geometry
/// (verified by tests/test_linear_ring.cpp against a refined setting and, at
/// t = 0, against the closed-form bin integrals of the Gaussian).
struct LinearRingOptions {
  /// Spectral cutoff: k and kappa are integrated up to cutoff_sigmas / sigma,
  /// where the Gaussian factor is exp(-cutoff_sigmas^2 / 2).
  double cutoff_sigmas = 8.5;
  /// G_R(k) is integrated over R_c +- radial_extent_sigmas * sigma.
  double radial_extent_sigmas = 8.0;
  /// Largest phase advance [rad] of any oscillatory factor across one
  /// quadrature panel (in k, in kappa and in R).  An n-point Gauss-Legendre
  /// rule integrates exp(i w x) over a panel of phase advance 2 w with a
  /// relative error of about 2.2e-18 w^16 for n = 8: 1.4e-15 at 3 rad.
  double panel_phase_rad = 3.0;
  /// Gauss-Legendre points per panel.
  int gauss_points = 8;
  /// Gauss-Legendre points for the radial integral of J1 across one bin.
  int bin_gauss_points = 6;
  /// The first k and kappa panels are subdivided geometrically this many
  /// times towards zero.  The complete integrand is an entire function of
  /// (k, kappa) (cos(sqrt(M) t) is entire in the polynomial matrix M), but
  /// the fast and slow terms are evaluated separately and each depends on the
  /// direction of (k, kappa); the grading guards the origin against that.
  /// The test compares against grading_levels = 0.
  int grading_levels = 6;
};

struct LinearRingResult {
  /// d(bin integral)/dA at A = 0, same layout and units as RingResult::bins.
  std::vector<RingBin> bins;
  /// Sum over bins of |d(bin integral)/dA|.
  std::array<double, kRingQuantities> norm{};
  /// d(flank transport)/dA, positive along the normal away from the ring.
  double flank_inner_energy_J = 0.0, flank_outer_energy_J = 0.0;
  double flank_inner_mass_kg = 0.0, flank_outer_mass_kg = 0.0;
  int k_points = 0, kappa_points = 0, radial_points = 0;
};

/// Linear response at time t_s >= 0 for the physical and geometric parameters
/// of `c` (the mesh parameters of `c` are not used).  Throws
/// ReferenceError(kInvalidInput) for invalid input, in particular if the
/// radial quadrature range would reach R <= 0.
LinearRingResult SolveLinearRing(const RingConfig& c, double t_s,
                                 const LinearRingOptions& options = LinearRingOptions());

}  // namespace AMPS::MHD::Reference::Cylindrical

#endif  // AMPS_MHD_REFERENCE_CYLINDRICAL_LINEAR_RING_HPP
