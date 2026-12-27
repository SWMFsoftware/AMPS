// amps_mhd/problems/meridian.hpp
//
// Problem packs of the spherical-meridian solver for part 2, stage A (owner
// decision DECISIONS.md item 20): the packs `axial_wave` and `magnetic_ring`
// of proposal draft 3.1, section 3.5, with the analytic data of section 12
// and Appendix B2.  Both are NON-SOLAR: they contain no solar constant and
// are built with the solar packs switched off.
//
// STATUS: stage A, EXPERIMENTAL.  Nothing here is qualified until the gates
// of DECISIONS.md item 21 are approved and met.
//
// Common background (section 12)
// ------------------------------
// A static uniform medium without gravity or heating, threaded by a uniform
// field along the polar axis z:
//   rho = const,  p = rho a^2 / gamma,  v = 0,  B = B_z z_hat,
//   B_z = sqrt(mu0 rho) v_A,
// with the Alfven speed v_A and the sound speed a (a = 1.5 v_A in every
// fixture: the slow and Alfven speeds coincide along the field, the fast
// speed does not).  In spherical components
//   B_r = B_z cos(theta),  B_theta = -B_z sin(theta),
// and the flux function is  Psi = pi R^2 B_z  (flux through the disc of
// radius R, positive along +z; amps_mhd/meridian_induction.hpp).
//
// Pack `axial_wave`
// -----------------
//   UniformAxialField  the background itself (balance tests of section 11);
//   RestGas            the same gas without a field (constant pressure);
//   TorsionalWave      the linear torsional Alfven wave of section 12,
//       dv_phi = eps v_A (R / r_max) cos[k (z - v_A t)],
//       dB_phi = -sqrt(mu0 rho) dv_phi,
//     an exact solution of the LINEARISED equations travelling along +z; the
//     neglected terms (centrifugal force, pressure and tension of B_phi) are
//     of second order in eps.  Period 2 pi / (k v_A);
//   FluxLoop           a compact smooth poloidal flux loop carried rigidly
//     along the axis by a prescribed uniform velocity v_z (kinematic
//     induction test of section 12 item 1; the solver holds the fluid fixed),
//       Psi(R, z, t) = Psi_0(R, z - v_z t),
//       Psi_0 = A (R/a)^2 (1 - s^2)^m  for s < 1, else 0,
//       s^2 = [(R - R_0)^2 + (z - z_0)^2] / a^2.
//     The factor (R/a)^2 keeps the field regular on the axis; Psi_0 has m - 1
//     and B has m - 2 continuous derivatives across s = 1.
//
// Pack `magnetic_ring` (Appendix B2, profile magnetic-ring-1)
// -----------------------------------------------------------
//   MagneticRing       the background with a Gaussian overpressure centred on
//     the ring (R, z) = (1.4, 0.5) r0 at constant density,
//       p = p0 { 1 + 0.2 exp( -[(R - 1.4 r0)^2 + (z - 0.5 r0)^2] / (2 (0.04 r0)^2) ) },
//     compared at t = 0.1 r0 / sqrt(a^2 + v_A^2) with an independent
//     cylindrical calculation (reference/cylindrical).
//
// Every class is pure analytic data (amps_mhd/meridian_solver.hpp,
// MeridianProblem): the same function gives the initial state and the
// exterior state of `exterior` boundaries.  All quantities are SI; angles in
// radians; components along (r, theta, phi).  The classes are meant for the
// spherical mesh; on the Cartesian slab R and z have no meaning.
//
// Failure behaviour: the factories return Code::invalid_input for
// non-finite or non-positive parameters; MakeProblem returns
// Code::unsupported for a name that is not in the allowlist.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/state.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Meridian {

// The static background of section 12.  Defaults: the SI values of the named
// fixture magnetic-ring-1 (Appendix B2).
struct AxialBackground {
  double r0_m = 1.0;           // length unit of the fixture [m]
  double rho_kg_m3 = 1.0;      // density [kg m^-3]
  double alfven_m_s = 1.0;     // Alfven speed v_A [m s^-1]
  double sound_m_s = 1.5;      // sound speed a [m s^-1]
  double gamma = 5.0 / 3.0;    // ratio of specific heats
  double mu0 = kMu0;           // vacuum permeability [H m^-1]
  double Bz_T() const;         // sqrt(mu0 rho) v_A
  double p_Pa() const;         // rho a^2 / gamma
  double fast_m_s() const;     // sqrt(a^2 + v_A^2): fast speed across the field
};
Status Validate(const AxialBackground& b);

// ---- pack axial_wave ---------------------------------------------------------

struct TorsionalWaveParameters {
  AxialBackground background;
  double epsilon = 1e-4;       // amplitude of v_phi in units of v_A at R = r_max; either sign
  double r_max_m = 2.0;        // normalising radius [m] (section 12: 2 r0)
  double k_rad_m = 0.0;        // wavenumber along z [rad m^-1]; 0 selects 2 pi / r0
  double wavenumber() const;   // the wavenumber actually used
  double period_s() const;     // 2 pi / (k v_A)
};

struct FluxLoopParameters {
  AxialBackground background;  // density and pressure of the fixed fluid; its B_z is NOT added
  double amplitude_Wb = 0.0;   // A [Wb]
  double R0_m = 0.0;           // cylindrical radius of the centre [m], >= 0
  double z0_m = 0.0;           // height of the centre at t = 0 [m]
  double radius_m = 0.0;       // support radius a [m], > 0
  int exponent = 6;            // m, 3..16 (B has m - 2 continuous derivatives)
  double vz_m_s = 0.0;         // translation speed along +z [m s^-1]; either sign
};
// Flux function of the loop [Wb] at cylindrical radius R, height z and time t
// (the exact solution against which the test compares the face fluxes).
double FluxLoopPsiWb(const FluxLoopParameters& p, double R_m, double z_m, double time_s);

// ---- pack magnetic_ring ------------------------------------------------------

struct MagneticRingParameters {
  AxialBackground background;
  double amplitude = 0.2;        // relative overpressure at the ring centre
  double centre_R_r0 = 1.4;      // ring centre, cylindrical radius in units of r0
  double centre_z_r0 = 0.5;      // ring centre, height in units of r0
  double sigma_r0 = 0.04;        // standard deviation in units of r0
  double r_max_r0 = 2.0;         // outer radius of the shell in units of r0
  double stop_s() const;         // 0.1 r0 / sqrt(a^2 + v_A^2)
};

// Comparison geometry frozen by Appendix B2 (units of r0): 32 x 32 uniform
// bins and two flank surfaces of constant R.  The flank normals point away
// from the ring: -R at the inner flank, +R at the outer one.
struct RingComparison {
  double R_min = 1.15, R_max = 1.65, z_min = 0.25, z_max = 0.75;
  int bins_R = 32, bins_z = 32;
  double flank_inner_R = 1.34, flank_outer_R = 1.46, flank_z_min = 0.4, flank_z_max = 0.6;
};

// ---- factories ---------------------------------------------------------------
using ProblemPtr = std::shared_ptr<const MeridianProblem>;
Result<ProblemPtr> MakeUniformAxialField(const AxialBackground& b);
Result<ProblemPtr> MakeRestGas(const AxialBackground& b);
Result<ProblemPtr> MakeTorsionalWave(const TorsionalWaveParameters& p);
Result<ProblemPtr> MakeFluxLoop(const FluxLoopParameters& p);
Result<ProblemPtr> MakeMagneticRing(const MagneticRingParameters& p);

// ---- registry (explicit allowlist, section 3.5) --------------------------------
// Named, versioned profiles that a deck may select.  Stage A enables
//   magnetic-ring-1     the B2 fixture with its SI defaults.
// Every other name is refused with Code::unsupported.
const std::vector<std::string>& AllowedProblems();
Status CheckAllowed(const std::string& problem);
Result<ProblemPtr> MakeProblem(const std::string& problem);

}  // namespace AMPS::MHD::Meridian
