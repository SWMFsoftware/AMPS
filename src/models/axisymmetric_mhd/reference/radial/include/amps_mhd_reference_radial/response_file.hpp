// amps_mhd_reference_radial/response_file.hpp
//
// Self-describing text file of one response.
//
// Layout (plain ASCII, lines end with a single line feed):
//
//   format=amhd_reference_radial_response
//   format_version=1
//   equilibrium=wind                        wind | static | uniform
//   solar_radius_m=...                      R_sun [m]
//   gm_m3_per_s2=...                        GM [m^3 s^-2]
//   gamma=...                               adiabatic index
//   r0_m=...                                reference radius r0 [m]
//   rho0_kg_per_m3=...                      reference density rho0 [kg m^-3]
//   u0_m_per_s=...                          wind speed u0 [m s^-1]
//   uniform_pressure_pa=...                 pressure of the uniform state [Pa]
//   reference_pressure_pa=...               p0 [Pa], derived (checked on reading)
//   heating_amplitude_w_per_m3=...          Q0 [W m^-3], derived (checked on reading)
//   pulse_relative_amplitude=...            eps
//   pulse_half_width_m=...                  w [m]
//   pulse_centre_m=...                      r_c [m]
//   r_min_m=...  r_max_m=...                domain [m] (one key per line)
//   number_of_points=...                    N
//   courant_number=...                      C
//   number_of_steps=...                     Runge-Kutta steps of each run
//   time_step_s=...                         final_time_s / number_of_steps [s]
//   final_time_s=...                        time of the response [s]
//   filter_strength=0                       the code has no filter
//   columns=r_m d_rho_kg_per_m3 d_v_m_per_s d_p_pa rho_eq_kg_per_m3 v_eq_m_per_s p_eq_pa
//   data_checksum_fnv1a64=...               16 hexadecimal digits, see below
//   <N data lines>
//
// The header is every line up to the first line without '='.  Each data line
// holds seven numbers separated by single blanks: the radius [m], the three
// components of the response (d_rho [kg m^-3], d_v [m s^-1], d_p [Pa]) and
// the three analytic equilibrium values (rho [kg m^-3], v [m s^-1], p [Pa]).
// Every number is printed in scientific notation with exactly 17 significant
// digits (for example 1.7392500000000000e+09), which reproduces a binary64
// value exactly; the two counts (points, steps) are plain integers.
//
// The checksum is the 64-bit FNV-1a hash (offset basis 14695981039346656037,
// prime 1099511628211) of the bytes of the N data lines, line feeds included.
//
// The reader refuses (ReferenceError, kIo, with the file name and the line)
//   * a file that cannot be opened or does not end with a line feed,
//   * a header with a missing, repeated, unknown or malformed key,
//   * a number that is not completely parsed or not finite,
//   * a wrong number of data lines or of columns (a truncated file),
//   * a checksum that does not match the data,
//   * derived header values or equilibrium columns that do not match the
//     parameters, and a grid that is not the uniform grid of the header.
// The writer refuses an inconsistent profile in the same way and reports a
// failed write.

#ifndef AMPS_MHD_REFERENCE_RADIAL_RESPONSE_FILE_HPP
#define AMPS_MHD_REFERENCE_RADIAL_RESPONSE_FILE_HPP

#include <string>

#include "amps_mhd_reference_radial/response.hpp"

namespace AMPS::MHD::Reference::Radial {

/// Value of the header key "format".
inline constexpr char kResponseFileFormat[] = "amhd_reference_radial_response";
/// Value of the header key "format_version".
inline constexpr int kResponseFileFormatVersion = 1;

/// Writes `profile` to the file `path` (replacing it).  Throws kIo if the
/// profile is inconsistent (ValidateResponseProfile) or the file cannot be
/// written completely.
void WriteResponseFile(const std::string& path, const ResponseProfile& profile);

/// Reads a file written by WriteResponseFile.  The returned profile is equal
/// to the written one bit for bit.  Throws kIo for every defect listed above.
ResponseProfile ReadResponseFile(const std::string& path);

}  // namespace AMPS::MHD::Reference::Radial

#endif  // AMPS_MHD_REFERENCE_RADIAL_RESPONSE_FILE_HPP
