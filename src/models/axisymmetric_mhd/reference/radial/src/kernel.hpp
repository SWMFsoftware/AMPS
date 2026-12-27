// kernel.hpp -- private: the right-hand side of the three primitive equations
// at one point.  Used by the public point function PrimitiveTimeDerivative
// (model.cpp) and by the time integrator (solver.cpp), so that the residual
// test of the equilibria exercises exactly the arithmetic of the integrator.

#ifndef AMPS_MHD_REFERENCE_RADIAL_SRC_KERNEL_HPP
#define AMPS_MHD_REFERENCE_RADIAL_SRC_KERNEL_HPP

#include <cfloat>

namespace AMPS::MHD::Reference::Radial::Detail {

/// Working precision of the model and of the integrator.
using Real = long double;

/// Smallest significand of long double, in bits, with which the code is
/// qualified (x87 extended precision).  The closed-form qualification
/// resolves a response of 2e-9 of the background to better than 1e-6 of
/// itself; binary64 (53 bits) cannot do that.
inline constexpr int kRequiredSignificandBits = 64;
static_assert(LDBL_MANT_DIG >= kRequiredSignificandBits,
              "the radial reference requires a long double with a 64-bit significand");

/// Number of radial directions that contribute to the divergence of a radial
/// flow besides the radial one: div(v r_hat) = dv/dr + kSphericalFactor v / r.
inline constexpr Real kSphericalFactor = 2.0L;

/// Time derivatives of rho, v and p at one point.
///
///   gamma         adiabatic index [dimensionless]
///   inv_r         1 / r [m^-1]
///   gravity       GM / r^2 [m s^-2], the inward acceleration (positive)
///   heating_term  (gamma - 1) Q(r) [Pa s^-1]
///   rho, v, p     state [kg m^-3], [m s^-1], [Pa]
///   drho, dv, dp  radial derivatives [kg m^-4], [s^-1], [Pa m^-1]
///
/// The three lines are the equations of the header comment of model.hpp
/// solved for the time derivative:
///   d(rho)/dt = -( v d(rho)/dr + rho (dv/dr + 2 v / r) )
///   dv/dt     = -( v dv/dr + (1/rho) dp/dr + GM / r^2 )
///   dp/dt     = (gamma - 1) Q - ( v dp/dr + gamma p (dv/dr + 2 v / r) )
/// The caller guarantees rho > 0.
inline void EvaluateRates(Real gamma, Real inv_r, Real gravity, Real heating_term, Real rho,
                          Real v, Real p, Real drho, Real dv, Real dp, Real& rate_rho,
                          Real& rate_v, Real& rate_p) {
  const Real divergence = dv + kSphericalFactor * v * inv_r;  // div(v r_hat) [s^-1]
  rate_rho = -(v * drho + rho * divergence);
  rate_v = -(v * dv + dp / rho + gravity);
  rate_p = heating_term - (v * dp + gamma * p * divergence);
}

}  // namespace AMPS::MHD::Reference::Radial::Detail

#endif  // AMPS_MHD_REFERENCE_RADIAL_SRC_KERNEL_HPP
