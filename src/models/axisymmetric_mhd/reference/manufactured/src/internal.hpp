// internal.hpp -- private helpers of the manufactured reference field.
//
// Everything that defines the field is written ONCE here, in long double,
// and used by the point functions and by the cell quadrature alike:
//   * the wind,
//   * the surface shape r_s(theta', t) and its derivatives,
//   * the gradient of a level function,
//   * the smearing weights and the blend of the three states.
// The public functions round the results to double.
//
// Precision: x87 extended long double (64-bit significand).  The geometry
// (r - r_s, the tanh arguments) is formed in long double from the double
// arguments, so that the rounding of r_s (1e-16 relative, i.e. up to 3e-14 of
// a layer half-width on a 1024-cell mesh in double) does not enter the cell
// means at the level of their 1e-12 gate.  The jump states are the double
// states returned by SolveFastShock.

#ifndef AMPS_MHD_REFERENCE_MANUFACTURED_INTERNAL_HPP
#define AMPS_MHD_REFERENCE_MANUFACTURED_INTERNAL_HPP

#include <cmath>
#include <string>

#include "amps_mhd_reference/error.hpp"
#include "amps_mhd_reference_manufactured/field.hpp"
#include "amps_mhd_reference_manufactured/parameters.hpp"
#include "amps_mhd_reference_manufactured/surfaces.hpp"

namespace AMPS::MHD::Reference::Manufactured::Internal {

using LD = long double;

/// Full-precision text of a number for error messages.
std::string Fmt(LD value);

/// Throws kInvalidInput unless value is finite.
void RequireFinite(double value, const char* name, const char* where);
/// Throws kInvalidInput unless value is finite and > 0.
void RequirePositive(double value, const char* name, const char* where);

/// The validated parameters as long double, with the derived constants.
struct Constants {
  LD gamma = 0.0L;     ///< ratio of specific heats [1]
  LD mu0 = 0.0L;       ///< vacuum permeability [H m^-1]
  LD r0 = 0.0L;        ///< wind reference radius [m]
  LD rho0 = 0.0L;      ///< wind density at r0 [kg m^-3]
  LD p0 = 0.0L;        ///< wind pressure at r0 [Pa], rho0 GM/(3 r0)
  LD B0 = 0.0L;        ///< wind radial field at r0 [T], sqrt(mu0 rho0) vA0
  LD u0 = 0.0L;        ///< wind speed [m s^-1]
  LD R0 = 0.0L;        ///< apex radius of the front at t = 0 [m]
  LD r_ref = 0.0L;     ///< reference radius of the shear [m] (= R0)
  LD V = 0.0L;         ///< apex speed of the front [m s^-1]
  LD A = 0.0L;         ///< asphericity [1]
  LD kappa = 0.0L;     ///< shear [1]
  LD fc = 0.0L;        ///< contact fraction [1]
  LD D = 0.0L;         ///< contact density ratio [1]
  LD nw = 0.0L;        ///< smearing half-width [cells]
  double gamma_double = 0.0;  ///< gamma as handed to the jump roots
  double mu0_double = 0.0;    ///< mu0 as handed to the jump roots
  bool sheared = false;       ///< kappa != 0
  JumpNormalRule rule = JumpNormalRule::kUnshearedFront;
};

/// Validates the parameters (Validate) and converts them.
Constants MakeConstants(const Parameters& parameters);

/// Throws kInvalidInput unless t is finite and R0 + V t > 0.
void RequireTime(const Constants& c, double time_s, const char* where);

/// The wind at radius r: only rho, p, B_r depend on r; v_r = u0.
struct Wind {
  LD rho = 0.0L;  ///< rho0 (r0/r)^2
  LD p = 0.0L;    ///< p0 (r0/r)^3
  LD Br = 0.0L;   ///< B0 (r0/r)^2
};
inline Wind EvaluateWind(const Constants& c, LD r) {
  const LD inv_x = c.r0 / r;        // 1/x, x = r/r0
  const LD inv_x2 = inv_x * inv_x;
  Wind w;
  w.rho = c.rho0 * inv_x2;
  w.p = c.p0 * inv_x2 * inv_x;
  w.Br = c.B0 * inv_x2;
  return w;
}

/// Sheared angle theta' = theta - kappa ln(r/r_ref); theta itself if kappa = 0.
inline LD ShearedAngleLD(const Constants& c, LD r, LD theta) {
  return c.sheared ? theta - c.kappa * std::log(r / c.r_ref) : theta;
}

/// The front radius and its derivatives at parameter theta' and time t.
struct Shape {
  LD g = 0.0L;        ///< 1 - A sin^2 theta'  (in [1 - A, 1])
  LD rs = 0.0L;       ///< r_s = (R0 + V t) g [m]
  LD drs = 0.0L;      ///< d r_s/d theta' = -(R0 + V t) A sin 2 theta' [m]
  LD drs_dt = 0.0L;   ///< d r_s/d t = V g [m s^-1]
};
inline Shape EvaluateShape(const Constants& c, LD theta_prime, LD t) {
  const LD radius_scale = c.R0 + c.V * t;  // R0 + V t [m]
  const LD s = std::sin(theta_prime);
  const LD co = std::cos(theta_prime);
  Shape sh;
  sh.g = 1.0L - c.A * s * s;
  sh.rs = radius_scale * sh.g;
  // sin 2 theta' = 2 sin theta' cos theta'.  The "+ 0.0L" turns the -0 that
  // arises at theta' = 0 into +0 (no numerical effect, cleaner output).
  sh.drs = -radius_scale * c.A * (2.0L * s * co) + 0.0L;
  sh.drs_dt = c.V * sh.g;
  return sh;
}

/// Gradient of the level function G = r - f r_s(theta', t) at radius r, for
/// the shear kappa and the surface fraction f (1: front, f_c: contact):
///   dG/dr = 1 + kappa f r_s'/r,   (1/r) dG/dtheta = -f r_s'/r.
/// The two components cannot vanish together (gth = 0 implies gr = 1), so
/// |grad G| > 0 everywhere.
struct Gradient {
  LD gr = 0.0L;    ///< dG/dr
  LD gth = 0.0L;   ///< (1/r) dG/dtheta
  LD norm = 0.0L;  ///< |grad G| > 0
};
inline Gradient EvaluateGradient(LD kappa, LD fraction, LD r, LD drs) {
  const LD slope = fraction * drs / r;  // f r_s'/r
  Gradient g;
  g.gr = 1.0L + kappa * slope;
  g.gth = -slope + 0.0L;  // "+ 0.0L": -0 becomes +0
  g.norm = std::sqrt(g.gr * g.gr + g.gth * g.gth);
  return g;
}

/// The front radius, its slope and the two inner states at one theta'; all
/// the quadrature needs from the jump solution.
struct StatesLD {
  LD rs = 0.0L;                   ///< r_s(theta', t)
  LD drs = 0.0L;                  ///< d r_s / d theta'
  LD q2[kComponentCount] = {};    ///< downstream state
  LD q3[kComponentCount] = {};    ///< ejecta state
};

/// Smearing weights at radius r for the front radius rs and slope drs.
struct Weights {
  LD ds = 0.0L;  ///< d_s = G_s/|grad G_s| [m]
  LD dc = 0.0L;  ///< d_c = G_c/|grad G_c| [m]
  LD ws = 0.0L;  ///< w_s = n_w h r_s [m]
  LD wc = 0.0L;  ///< w_c = n_w h f_c r_s [m]
  LD ss = 0.0L;  ///< s_s = (1 - tanh(d_s/w_s))/2
  LD sc = 0.0L;  ///< s_c = (1 - tanh(d_c/w_c))/2
};
inline Weights EvaluateWeights(const Constants& c, LD h, LD r, LD rs, LD drs) {
  const Gradient front = EvaluateGradient(c.kappa, 1.0L, r, drs);
  const Gradient contact = EvaluateGradient(c.kappa, c.fc, r, drs);
  Weights w;
  w.ds = (r - rs) / front.norm;
  w.dc = (r - c.fc * rs) / contact.norm;
  w.ws = c.nw * h * rs;
  w.wc = c.nw * h * c.fc * rs;
  w.ss = 0.5L * (1.0L - std::tanh(w.ds / w.ws));
  w.sc = 0.5L * (1.0L - std::tanh(w.dc / w.wc));
  return w;
}

/// The smeared field q = q1 + s_s (q2 - q1) + s_c (q3 - q2) at radius r, for
/// the states `s` of the point's theta'.  Components that vanish in all three
/// states (v_phi, B_phi) come out as exact zeros; the pressure, velocity and
/// field differences q3 - q2 are exact zeros.
inline void EvaluateSmeared(const Constants& c, LD h, LD r, const StatesLD& s, LD* q,
                            Weights* weights_out = nullptr) {
  const Weights w = EvaluateWeights(c, h, r, s.rs, s.drs);
  const Wind wind = EvaluateWind(c, r);
  LD q1[kComponentCount] = {};
  q1[kRho] = wind.rho;
  q1[kPressure] = wind.p;
  q1[kVr] = c.u0;
  q1[kBr] = wind.Br;
  for (std::size_t k = 0; k < kComponentCount; ++k) {
    q[k] = q1[k] + w.ss * (s.q2[k] - q1[k]) + w.sc * (s.q3[k] - s.q2[k]);
  }
  if (weights_out != nullptr) *weights_out = w;
}

/// Front data at parameter theta' (long double argument); the body of
/// ComputeFrontData.  `where` names the public routine in error messages.
FrontData SolveFront(const Constants& c, LD theta_prime, LD time_s, const char* where);

/// The states of a FrontData as long double, for the quadrature.  Throws
/// kNonPhysicalState if the jump is not an admissible fast shock.
StatesLD ToStatesLD(const Constants& c, LD theta_prime, LD time_s, const FrontData& front,
                    const char* where);

}  // namespace AMPS::MHD::Reference::Manufactured::Internal

#endif  // AMPS_MHD_REFERENCE_MANUFACTURED_INTERNAL_HPP
