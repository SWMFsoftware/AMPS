// amps_mhd_reference_manufactured/field.hpp
//
// The manufactured field at a point: sharp (three regions) and smeared.
// The field is manufactured, not a solution; see parameters.hpp.
//
// Definition at (r, theta, t), for the nine primitive components q:
//   theta' = theta - kappa ln(r / r_ref)
//   q1 = wind AT THE POINT (r, theta)
//   q2, q3 = downstream and ejecta states of the front point with the same
//            theta' (for kappa = 0: on the same radial ray)
//   d_s = G_s/|grad G_s|,  d_c = G_c/|grad G_c|            at the point
//   w_s = n_w h r_s(theta', t),  w_c = n_w h f_c r_s(theta', t)
//   s_s = (1 - tanh(d_s/w_s))/2,  s_c = (1 - tanh(d_c/w_c))/2
//   q   = q1 + s_s (q2 - q1) + s_c (q3 - q2)
// h is the logarithmic step of the radial mesh, h = ln(r_max/r_min)/N_r,
// supplied by the caller.  s = 1 well inside a surface, 0 well outside.
// v_phi and B_phi are exactly zero; the tag C equals s_c.
//
// The vector components of q2, q3 are the (r, theta) components of the states
// at the front point and are used unchanged as (r, theta) components at the
// field point (for kappa = 0 both points share the basis).

#ifndef AMPS_MHD_REFERENCE_MANUFACTURED_FIELD_HPP
#define AMPS_MHD_REFERENCE_MANUFACTURED_FIELD_HPP

#include "amps_mhd_reference_manufactured/parameters.hpp"
#include "amps_mhd_reference_manufactured/surfaces.hpp"

namespace AMPS::MHD::Reference::Manufactured {

/// The three regions of the sharp (unsmeared) field.
enum class Region : int {
  kUpstream = 1,  ///< G_s > 0: the wind
  kSheath = 2,    ///< G_s <= 0 and G_c >= 0: between contact and front
  kEjecta = 3     ///< G_c < 0: inside the contact
};

/// The three sharp states that the smeared field blends at a point.
struct SharpStates {
  double theta_prime_rad = 0.0;  ///< sheared angle of the point
  Primitive wind{};              ///< state 1: the wind at the point itself
  Primitive downstream{};        ///< state 2 of the front point with theta'
  Primitive ejecta{};            ///< state 3 of the front point with theta'
  Region region = Region::kUpstream;  ///< region of the point
};

/// Region of the point (r, theta) at time t from the signs of G_s and G_c.
/// Needs no jump solution.  Throws kInvalidInput for bad arguments.
Region ClassifyPoint(const Parameters& parameters, double r_m, double theta_rad, double time_s);

/// The three sharp states at a point and its region.  Throws as
/// ComputeFrontData, and kNonPhysicalState if the jump at theta' is not an
/// admissible fast shock.
SharpStates ComputeSharpStates(const Parameters& parameters, double r_m, double theta_rad,
                               double time_s);

/// The sharp field: the state of the region the point lies in.
Primitive SharpField(const Parameters& parameters, double r_m, double theta_rad, double time_s);

/// The smeared field with its ingredients.
struct SmearedSample {
  Primitive q{};                       ///< the smeared field
  double theta_prime_rad = 0.0;
  double front_distance_m = 0.0;       ///< d_s
  double contact_distance_m = 0.0;     ///< d_c
  double front_half_width_m = 0.0;     ///< w_s
  double contact_half_width_m = 0.0;   ///< w_c
  double front_weight = 0.0;           ///< s_s
  double contact_weight = 0.0;         ///< s_c
};

/// Smeared field at (r, theta, t) for the logarithmic mesh step h.  One jump
/// solution per call (about 0.1 ms); to evaluate many points with the same
/// theta' use the overload below.
/// Throws kInvalidInput (arguments, h <= 0), kNonPhysicalState (the jump at
/// theta' is not an admissible fast shock, or rho <= 0 or p <= 0 results),
/// and everything ComputeFrontData throws.
Primitive SmearedField(const Parameters& parameters, double h, double r_m, double theta_rad,
                       double time_s);

/// Smeared field at (r, theta) given the front data of the point's sheared
/// angle: front must be ComputeFrontData(parameters, ShearedAngle(parameters,
/// r_m, theta_rad), t), which is checked bit for bit on theta' (kInvalidInput
/// otherwise).  For kappa = 0 one FrontData serves a whole radial ray.
Primitive SmearedField(const Parameters& parameters, double h, double r_m, double theta_rad,
                       const FrontData& front);

/// As SmearedField, also returning distances, widths and weights.
SmearedSample EvaluateSmearedField(const Parameters& parameters, double h, double r_m,
                                   double theta_rad, const FrontData& front);

}  // namespace AMPS::MHD::Reference::Manufactured

#endif  // AMPS_MHD_REFERENCE_MANUFACTURED_FIELD_HPP
