// amps_mhd_reference/units.hpp
//
// Frozen SI unit system of the planar benchmark (proposal v3, Section 10 and
// Appendix E1).  The reference library works in SI internally; these values
// only convert the fixture-unit numbers of the specification to SI.
//
//   d   = 1e-17 kg m^-3                    density unit
//   u   = 1e6 m s^-1                       velocity unit
//   p*  = d u^2 = 1e-5 Pa                  pressure / energy-density unit
//   B*  = sqrt(mu0 p*)  [T]                magnetic-field unit
//   mu0 = 1.25663706212e-6 H m^-1          (CODATA 2018 value frozen by Sec. 10)
//   gamma = 5/3                            adiabatic index of the fixture
//
// With B measured in B*, the magnetic pressure B^2/(2 mu0) equals
// (B/B*)^2 p*/2, i.e. the fixture uses Heaviside-Lorentz-like scaling in which
// the factor mu0 disappears.  A dimensionless result (e.g. a compression ratio)
// is therefore the same in fixture units and in SI.

#ifndef AMPS_MHD_REFERENCE_UNITS_HPP
#define AMPS_MHD_REFERENCE_UNITS_HPP

#include <cmath>

namespace AMPS::MHD::Reference::BenchmarkUnits {

/// Density unit d [kg m^-3].
constexpr double kDensity_kg_m3 = 1.0e-17;
/// Velocity unit u [m s^-1].
constexpr double kVelocity_m_s = 1.0e6;
/// Vacuum permeability frozen by Section 10 [H m^-1].
constexpr double kMu0_H_m = 1.25663706212e-6;
/// Adiabatic index of the planar fixture and of the piston tests.
constexpr double kGamma = 5.0 / 3.0;
/// Pressure unit p* = d u^2 [Pa].
constexpr double kPressure_Pa = kDensity_kg_m3 * kVelocity_m_s * kVelocity_m_s;

/// Magnetic-field unit B* = sqrt(mu0 p*) [T] (not constexpr: uses std::sqrt).
inline double FieldUnit_T() { return std::sqrt(kMu0_H_m * kPressure_Pa); }

}  // namespace AMPS::MHD::Reference::BenchmarkUnits

#endif  // AMPS_MHD_REFERENCE_UNITS_HPP
