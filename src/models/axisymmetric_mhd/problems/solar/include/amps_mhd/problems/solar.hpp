// amps_mhd/problems/solar.hpp
//
// Solar problem packs of the spherical-meridian solver for part 2, stage B
// (owner decisions DECISIONS.md items 20 and 30): the packs `wind` and `cap`
// of proposal draft 3.1, section 3.5, with the analytic data of sections 8
// and 9.4 and Appendix B1 and B3 item 1.  They are built only with
// AMHD_SOLAR=ON; a build without them refuses the profile `solar-cap-1`.
//
// STATUS: stage B, EXPERIMENTAL.  Nothing here is qualified until the rows of
// DECISIONS.md item 30 are met.  The data are VERIFICATION INPUTS chosen to
// admit a known solution (v3 §8); they are not a model of an event.
//
// Pack `wind`
// -----------
// With x = r / r0 the steady verification wind of §8 is
//   v_r = u0,   rho = rho0 x^-2,   B_r = B0 x^-2,   p = p0 x^-3,
//   p0 = rho0 GM / (3 r0),   B0 = sqrt(mu0 rho0) v_A0,
// with every transverse component zero, under point-mass gravity and the
// prescribed heating per volume
//   Q(r) = Q0 x^-4,   Q0 = (2 gamma - 3)/(gamma - 1) u0 p0 / r0.
// Radial mass flux and radial magnetic flux are constant, and
// dp/dr = -rho GM / r^2.  The flux function is
//   Psi = 2 pi r0^2 B0 (1 - cos(theta))            [Wb],
// the open flux between the axis and the cone of colatitude theta.
//
// The static control of B3 item 1 with the same base values is
//   rho = rho0 exp[3 (r0/r - 1)],   p = c_T^2 rho,   c_T^2 = p0/rho0 = GM/(3 r0),
// at rest, without heating, with either no field or the radial field above.
//
// Both may carry the small pressure pulse of DECISIONS.md item 30,
// definition 4, at unchanged density and velocity:
//   dp = eps p_q(r) cos^4[pi (r - r_c)/(2 w)]  for |r - r_c| < w, else 0.
// The quiet state (MeridianProblem::QuietState) never contains the pulse.
//
// Pack `cap` (the primary meridional driver of §9.4)
// ---------------------------------------------------
// A finite-duration inflow of tagged material through the fixed inner radius
// of the wind.  With the time profile S(y) = sin^2(pi y) on 0 < y < 1 (zero
// elsewhere), the angular window
//   W(theta) = 1                                         theta <= theta_core,
//            = cos^2[pi (theta - theta_core)/(2 (theta_edge - theta_core))]
//                                          theta_core < theta < theta_edge,
//            = 0                                         theta >= theta_edge
// (W = 1 at every angle for the uniform drive) and g = W S(t/T), the state
// imposed at r = r0 is
//   v_r = u0 + du g,   rho = rho0 (1 + G g),   p = p0 (1 + G g),   B_r = B0,
// with zero transverse components.  The tag is 1 wherever g > 0 and 0
// elsewhere: it marks the whole injected parcel during the pulse.  Field-
// parallel inflow has zero tangential electric field: the boundary voltage
// is zero.
//
// On a boundary face the state is taken at g = W_mean S(t/T), with W_mean the
// solid-angle mean of the window over the face, and the tag of the face is
// the solid-angle fraction of the face on which g > 0 (exactly 0 or 1 unless
// the face straddles theta_edge).  DECISIONS.md item 31, readings e and f.
//
// Outside the domain, r < r0, MeridianProblem::State continues the driven
// state along the wind profile, with g taken at the point:
//   v_r = u0 + du g,  rho = rho_wind(r) (1 + G g),  p = p_wind(r) (1 + G g).
// The solver uses these values only as ghost cells of the inflow boundary
// (they bound the limited slope of the first cell); the boundary flux itself
// is the flux of the face state above.
//
// Every class is pure analytic data.  All quantities are SI; angles in
// radians; components along (r, theta, phi).
//
// Failure behaviour: the factories return Code::invalid_input for
// non-finite or out-of-range parameters.  A wind whose base inflow is not
// faster than the fast speed is refused by the solver, not here.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/state.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Solar {

constexpr double kSolarRadius_m = 6.957e8;           // R_sun of v3 §8 [m]
constexpr double kSolarGM_m3_s2 = 1.3271244e20;      // GM_sun of v3 §8 [m^3 s^-2]
// Half-angle [rad] over which the tracks of a cap run fit the shape of the
// front a second time (DECISIONS.md item 40, part A1; item 31, reading ae;
// amps_mhd/analysis/meridian_tracker.hpp, SECOND READING): 2.109375 degrees,
// which is six column widths of the 1,024x256 mesh of section 16.  It is a
// constant of the pack and not a deck key: the decks of the campaign do not
// change, and the campaign scorer verifies from the tracks table that an
// archive was written with it.
constexpr double kSecondNormalHalfAngle_rad = 2.109375 * 3.14159265358979323846264338327950288 / 180.0;

// The constants of the verification wind (v3 §8; the card of B1).
struct WindParameters {
  double r0_m = 2.5 * kSolarRadius_m;   // base radius [m] (r_min_m of the card: 1739250000)
  double gm_m3_s2 = kSolarGM_m3_s2;     // GM of the point mass [m^3 s^-2]
  double rho0_kg_m3 = 1e-14;            // base density [kg m^-3]
  double u0_m_s = 6e5;                  // wind speed [m s^-1]
  double alfven0_m_s = 2e5;             // base Alfven speed [m s^-1]
  double gamma = 1.6666666666666667;    // ratio of specific heats (the card's digits)
  double mu0 = kMu0;                    // vacuum permeability [H m^-1]
  double p0_Pa() const;                 // rho0 GM / (3 r0)
  double B0_T() const;                  // sqrt(mu0 rho0) v_A0
  double sound0_m_s() const;            // sqrt(gamma p0 / rho0): adiabatic sound speed at the base
  double heating0_W_m3() const;         // Q0 = (2 gamma - 3)/(gamma - 1) u0 p0 / r0
  double isothermal2_m2_s2() const;     // c_T^2 = p0 / rho0 = GM / (3 r0)
};
Status Validate(const WindParameters& w);

// The pressure pulse of DECISIONS.md item 30, definition 4.  epsilon = 0: none.
struct PulseParameters {
  double epsilon = 0.0;       // relative amplitude of the pressure perturbation
  double centre_m = 0.0;      // r_c [m]
  double half_width_m = 0.0;  // w [m]
};

enum class Drive { none, uniform, localized };
const char* DriveName(Drive d);

// The driver of §9.4 with the card's defaults (B1).
struct DriverParameters {
  Drive drive = Drive::none;
  double duration_s = 3600.0;                  // T (pulse_duration_s)
  double delta_u_m_s = 1.4e6;                  // du (pulse_delta_u_m_s)
  double gain = 2.0;                           // G (pulse_gain): density and pressure reach 1 + G
  double core_angle_rad = 0.4363323129985824;  // theta_core: 25 degrees
  double edge_angle_rad = 0.7853981633974483;  // theta_edge: 45 degrees
};
Status Validate(const DriverParameters& d);

// ---- point and face values of the driver (also used by the tests) ------------
// Time profile S(t/T) = sin^2(pi t/T) for 0 < t < T, else 0.
double TimeProfile(const DriverParameters& d, double time_s);
// Window W(theta) at a point (1 for the uniform drive, 0 for none).
double Window(const DriverParameters& d, double theta_rad);
// Solid-angle mean of the window over theta_lo..theta_hi:
//   int W sin(theta) d(theta) / (cos(theta_lo) - cos(theta_hi)).
double WindowFaceMean(const DriverParameters& d, double theta_lo_rad, double theta_hi_rad);
// Solid-angle fraction of theta_lo..theta_hi on which the window is positive.
double WindowFaceSupport(const DriverParameters& d, double theta_lo_rad, double theta_hi_rad);

// ---- point values of the two equilibria (also used by the tests) ----------------
// The wind at radius r: density [kg m^-3], pressure [Pa], radial field [T];
// the speed is u0.
struct RadialProfile {
  double rho = 0.0, p = 0.0, B_r = 0.0;
};
RadialProfile WindAt(const WindParameters& w, double r_m);
// The static control at radius r (B_r as in the wind, or 0).
RadialProfile HydrostaticAt(const WindParameters& w, double r_m, bool radial_field);
// Relative pressure perturbation of the pulse at radius r: dp / p_q.
double PulseAt(const PulseParameters& pulse, double r_m);

// ---- factories -------------------------------------------------------------------
using ProblemPtr = std::shared_ptr<const MeridianProblem>;

// What a wind run consists of.  The quiet state is always the undriven wind
// without the pulse.  A driver whose drive is not `none` injects tag 0 (the
// solver must then be created with at least one tag); a zero drive disables
// the tracer (§9.4: "For zero drive explicitly disable the tracer").
struct WindSetup {
  WindParameters wind;
  PulseParameters pulse;
  DriverParameters driver;
};
// The wind, with an optional pulse and an optional driver.  Meant for
// MeridianBoundary::inflow at the inner and ::outflow at the outer radius,
// MeridianOptions::gm_m3_s2 = wind.gm_m3_s2 and MeridianOptions::heating.
Result<ProblemPtr> MakeWind(const WindSetup& setup);

struct HydrostaticSetup {
  WindParameters wind;        // base values; u0 and the heating are not used
  PulseParameters pulse;
  bool radial_field = false;  // the radial field of §8, or none
};
// The static control.  Meant for MeridianBoundary::exterior at both radii
// (DECISIONS.md item 30, definition 5), gravity and no heating.
Result<ProblemPtr> MakeHydrostatic(const HydrostaticSetup& setup);

// ---- registry (explicit allowlist, section 3.5) -----------------------------------
// Named, versioned profiles that a deck may select.  Stage B enables
//   solar-cap-1     the card of Appendix B1.
// Every other name is refused with Code::unsupported.
const std::vector<std::string>& AllowedProblems();
Status CheckAllowed(const std::string& problem);

}  // namespace AMPS::MHD::Solar
