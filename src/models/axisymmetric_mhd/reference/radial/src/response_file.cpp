// response_file.cpp -- writer and strict reader of the response text file
// (see response_file.hpp for the layout and the list of refusals).

#include "amps_mhd_reference_radial/response_file.hpp"

#include <cerrno>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace AMPS::MHD::Reference::Radial {

namespace {

/// FNV-1a, 64 bit: hash = (hash xor byte) * prime, starting from the basis.
constexpr std::uint64_t kFnvOffsetBasis = 14695981039346656037ULL;
constexpr std::uint64_t kFnvPrime = 1099511628211ULL;
/// Significant decimal digits of every number in the file; 17 digits
/// reproduce a binary64 number exactly.
constexpr int kSignificantDigits = 17;
/// Numbers per data line.
constexpr std::size_t kNumberOfColumns = 7;
/// Value of the header key "columns".
constexpr char kColumns[] =
    "r_m d_rho_kg_per_m3 d_v_m_per_s d_p_pa rho_eq_kg_per_m3 v_eq_m_per_s p_eq_pa";
/// Allowed relative deviation of the derived header values (p0, Q0) from the
/// values computed from the parameters; they are rounded once to binary64.
constexpr long double kDerivedRelativeTolerance = 1.0e-14L;
/// Hexadecimal digits of the checksum.
constexpr std::size_t kChecksumDigits = 16;

/// Header keys in the order in which they are written.  Every key is
/// required and no other key is accepted.
const char* const kHeaderKeys[] = {"format",
                                   "format_version",
                                   "equilibrium",
                                   "solar_radius_m",
                                   "gm_m3_per_s2",
                                   "gamma",
                                   "r0_m",
                                   "rho0_kg_per_m3",
                                   "u0_m_per_s",
                                   "uniform_pressure_pa",
                                   "reference_pressure_pa",
                                   "heating_amplitude_w_per_m3",
                                   "pulse_relative_amplitude",
                                   "pulse_half_width_m",
                                   "pulse_centre_m",
                                   "r_min_m",
                                   "r_max_m",
                                   "number_of_points",
                                   "courant_number",
                                   "number_of_steps",
                                   "time_step_s",
                                   "final_time_s",
                                   "filter_strength",
                                   "columns",
                                   "data_checksum_fnv1a64"};

std::uint64_t Fnv1a64(const char* data, std::size_t size) {
  std::uint64_t hash = kFnvOffsetBasis;
  for (std::size_t i = 0; i < size; ++i) {
    hash ^= static_cast<unsigned char>(data[i]);
    hash *= kFnvPrime;
  }
  return hash;
}

/// Scientific notation with one digit before and 16 after the point: always
/// exactly 17 significant digits, e.g. 1.7392500000000000e+09.
std::string FormatDouble(double value) {
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), "%.*e", kSignificantDigits - 1, value);
  return buffer;
}

std::string FormatChecksum(std::uint64_t hash) {
  char buffer[32];
  std::snprintf(buffer, sizeof(buffer), "%016llx", static_cast<unsigned long long>(hash));
  return buffer;
}

/// Refusal of a file: kIo with the file name and, if known, the line.
[[noreturn]] void Refuse(const char* where, const std::string& path, std::size_t line,
                         const std::string& message) {
  std::string text = path;
  if (line > 0) text += ":" + std::to_string(line);
  throw ReferenceError(ErrorKind::kIo, where, text + ": " + message);
}

/// A decimal floating-point number that fills the whole token and is finite.
/// Only the characters of a decimal number are accepted, so "nan", "inf",
/// hexadecimal floats and surrounding blanks are refused.
bool ParseDouble(const std::string& token, double* value) {
  if (token.empty()) return false;
  if (token.find_first_not_of("+-0123456789.eE") != std::string::npos) return false;
  errno = 0;
  char* end = nullptr;
  const double parsed = std::strtod(token.c_str(), &end);
  if (end != token.c_str() + token.size()) return false;
  if (!std::isfinite(parsed)) return false;
  *value = parsed;
  return true;
}

/// A non-negative decimal integer that fills the whole token.
bool ParseInteger(const std::string& token, long long* value) {
  if (token.empty() || token.find_first_not_of("0123456789") != std::string::npos) return false;
  errno = 0;
  char* end = nullptr;
  const long long parsed = std::strtoll(token.c_str(), &end, 10);
  if (errno != 0 || end != token.c_str() + token.size()) return false;
  *value = parsed;
  return true;
}

struct HeaderValue {
  std::string text;
  std::size_t line = 0;
};

}  // namespace

void WriteResponseFile(const std::string& path, const ResponseProfile& profile) {
  const char* where = "WriteResponseFile";
  long double reference_pressure = 0.0L;
  long double heating_amplitude = 0.0L;
  try {
    ValidateResponseProfile(profile);
    reference_pressure = ReferencePressurePa(profile.parameters);
    heating_amplitude = HeatingAmplitudeWPerM3(profile.parameters);
  } catch (const ReferenceError& error) {
    Refuse(where, path, 0, std::string("refusing to write an inconsistent profile: ") +
                               error.what());
  }

  // Data lines first: the header carries their checksum.
  std::string data;
  const std::size_t size = profile.r_m.size();
  data.reserve(size * kNumberOfColumns * (kSignificantDigits + 8));
  for (std::size_t k = 0; k < size; ++k) {
    const double row[kNumberOfColumns] = {profile.r_m[k],
                                          profile.d_density_kg_per_m3[k],
                                          profile.d_velocity_m_per_s[k],
                                          profile.d_pressure_pa[k],
                                          profile.equilibrium_density_kg_per_m3[k],
                                          profile.equilibrium_velocity_m_per_s[k],
                                          profile.equilibrium_pressure_pa[k]};
    for (std::size_t column = 0; column < kNumberOfColumns; ++column) {
      if (column > 0) data += ' ';
      data += FormatDouble(row[column]);
    }
    data += '\n';
  }

  const Parameters& q = profile.parameters;
  std::ostringstream header;
  header << "format=" << kResponseFileFormat << '\n'
         << "format_version=" << kResponseFileFormatVersion << '\n'
         << "equilibrium=" << ToString(q.equilibrium) << '\n'
         << "solar_radius_m=" << FormatDouble(q.solar_radius_m) << '\n'
         << "gm_m3_per_s2=" << FormatDouble(q.gm_m3_per_s2) << '\n'
         << "gamma=" << FormatDouble(q.gamma) << '\n'
         << "r0_m=" << FormatDouble(q.r0_m) << '\n'
         << "rho0_kg_per_m3=" << FormatDouble(q.rho0_kg_per_m3) << '\n'
         << "u0_m_per_s=" << FormatDouble(q.u0_m_per_s) << '\n'
         << "uniform_pressure_pa=" << FormatDouble(q.uniform_pressure_pa) << '\n'
         << "reference_pressure_pa=" << FormatDouble(static_cast<double>(reference_pressure))
         << '\n'
         << "heating_amplitude_w_per_m3=" << FormatDouble(static_cast<double>(heating_amplitude))
         << '\n'
         << "pulse_relative_amplitude=" << FormatDouble(q.pulse_relative_amplitude) << '\n'
         << "pulse_half_width_m=" << FormatDouble(q.pulse_half_width_m) << '\n'
         << "pulse_centre_m=" << FormatDouble(q.pulse_centre_m) << '\n'
         << "r_min_m=" << FormatDouble(q.r_min_m) << '\n'
         << "r_max_m=" << FormatDouble(q.r_max_m) << '\n'
         << "number_of_points=" << profile.number_of_points << '\n'
         << "courant_number=" << FormatDouble(profile.courant_number) << '\n'
         << "number_of_steps=" << profile.number_of_steps << '\n'
         << "time_step_s=" << FormatDouble(profile.time_step_s) << '\n'
         << "final_time_s=" << FormatDouble(profile.final_time_s) << '\n'
         << "filter_strength=" << FormatDouble(profile.filter_strength) << '\n'
         << "columns=" << kColumns << '\n'
         << "data_checksum_fnv1a64=" << FormatChecksum(Fnv1a64(data.data(), data.size()))
         << '\n';

  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  if (!out) Refuse(where, path, 0, "cannot open the file for writing");
  out << header.str() << data;
  out.flush();
  if (!out) Refuse(where, path, 0, "write failed (disk full or file removed?)");
  out.close();
  if (!out) Refuse(where, path, 0, "closing the file failed");
}

ResponseProfile ReadResponseFile(const std::string& path) {
  const char* where = "ReadResponseFile";

  std::string content;
  {
    std::ifstream in(path, std::ios::binary);
    if (!in) Refuse(where, path, 0, "cannot open the file");
    std::ostringstream buffer;
    buffer << in.rdbuf();
    if (in.bad()) Refuse(where, path, 0, "read error");
    content = buffer.str();
  }
  if (content.empty()) Refuse(where, path, 0, "the file is empty");
  if (content.back() != '\n') {
    Refuse(where, path, 0, "the file does not end with a line feed (truncated file)");
  }

  // Lines as (offset, length) pairs into `content`, without the line feeds.
  std::vector<std::pair<std::size_t, std::size_t>> lines;
  for (std::size_t begin = 0; begin < content.size();) {
    const std::size_t end = content.find('\n', begin);
    lines.emplace_back(begin, end - begin);
    begin = end + 1;
  }

  // Header: every line up to the first one without '='.
  std::map<std::string, HeaderValue> header;
  std::size_t first_data_line = lines.size();  // index into `lines`
  for (std::size_t i = 0; i < lines.size(); ++i) {
    const std::string line = content.substr(lines[i].first, lines[i].second);
    const std::size_t equals = line.find('=');
    if (equals == std::string::npos) {
      first_data_line = i;
      break;
    }
    const std::string key = line.substr(0, equals);
    if (key.empty() ||
        key.find_first_not_of("abcdefghijklmnopqrstuvwxyz0123456789_") != std::string::npos) {
      Refuse(where, path, i + 1, "malformed header key '" + key + "'");
    }
    if (header.count(key) != 0) Refuse(where, path, i + 1, "repeated header key '" + key + "'");
    header[key] = HeaderValue{line.substr(equals + 1), i + 1};
  }
  for (const char* key : kHeaderKeys) {
    if (header.count(key) == 0) {
      Refuse(where, path, 0, std::string("missing header key '") + key + "' (truncated file?)");
    }
  }
  const std::size_t known_keys = sizeof(kHeaderKeys) / sizeof(kHeaderKeys[0]);
  if (header.size() != known_keys) {
    for (const auto& entry : header) {
      bool known = false;
      for (const char* key : kHeaderKeys) known = known || entry.first == key;
      if (!known) {
        Refuse(where, path, entry.second.line, "unknown header key '" + entry.first + "'");
      }
    }
  }

  const auto text = [&](const char* key) -> const std::string& { return header[key].text; };
  const auto number = [&](const char* key) {
    double value = 0.0;
    if (!ParseDouble(header[key].text, &value)) {
      Refuse(where, path, header[key].line,
             std::string("'") + key + "' is not a finite decimal number: '" + header[key].text +
                 "'");
    }
    return value;
  };
  const auto integer = [&](const char* key) {
    long long value = 0;
    if (!ParseInteger(header[key].text, &value)) {
      Refuse(where, path, header[key].line,
             std::string("'") + key + "' is not a non-negative integer: '" + header[key].text +
                 "'");
    }
    return value;
  };

  if (text("format") != kResponseFileFormat) {
    Refuse(where, path, header["format"].line, "not a radial response file: format='" +
                                                  text("format") + "'");
  }
  if (integer("format_version") != kResponseFileFormatVersion) {
    Refuse(where, path, header["format_version"].line,
           "unsupported format_version '" + text("format_version") + "'");
  }
  if (text("columns") != kColumns) {
    Refuse(where, path, header["columns"].line, "unexpected column list '" + text("columns") +
                                                   "'");
  }

  ResponseProfile profile;
  Parameters& q = profile.parameters;
  try {
    q.equilibrium = EquilibriumFromString(text("equilibrium"));
  } catch (const ReferenceError& error) {
    Refuse(where, path, header["equilibrium"].line, error.what());
  }
  q.solar_radius_m = number("solar_radius_m");
  q.gm_m3_per_s2 = number("gm_m3_per_s2");
  q.gamma = number("gamma");
  q.r0_m = number("r0_m");
  q.rho0_kg_per_m3 = number("rho0_kg_per_m3");
  q.u0_m_per_s = number("u0_m_per_s");
  q.uniform_pressure_pa = number("uniform_pressure_pa");
  q.pulse_relative_amplitude = number("pulse_relative_amplitude");
  q.pulse_half_width_m = number("pulse_half_width_m");
  q.pulse_centre_m = number("pulse_centre_m");
  q.r_min_m = number("r_min_m");
  q.r_max_m = number("r_max_m");
  const long long points = integer("number_of_points");
  if (points < kInterpolationPoints || points > std::numeric_limits<int>::max()) {
    Refuse(where, path, header["number_of_points"].line,
           "number_of_points out of range: " + text("number_of_points"));
  }
  profile.number_of_points = static_cast<int>(points);
  profile.courant_number = number("courant_number");
  profile.number_of_steps = integer("number_of_steps");
  profile.time_step_s = number("time_step_s");
  profile.final_time_s = number("final_time_s");
  profile.filter_strength = number("filter_strength");
  const double reference_pressure = number("reference_pressure_pa");
  const double heating_amplitude = number("heating_amplitude_w_per_m3");

  // Derived header values must be those of the parameters.
  try {
    const long double p0 = ReferencePressurePa(q);  // validates the parameters
    const long double q0 = HeatingAmplitudeWPerM3(q);
    if (std::fabs(reference_pressure - p0) > kDerivedRelativeTolerance * std::fabs(p0)) {
      Refuse(where, path, header["reference_pressure_pa"].line,
             "reference_pressure_pa does not match the parameters");
    }
    if (std::fabs(heating_amplitude - q0) > kDerivedRelativeTolerance * std::fabs(q0)) {
      Refuse(where, path, header["heating_amplitude_w_per_m3"].line,
             "heating_amplitude_w_per_m3 does not match the parameters");
    }
  } catch (const ReferenceError& error) {
    if (error.kind() == ErrorKind::kIo) throw;
    Refuse(where, path, 0, std::string("invalid parameters in the header: ") + error.what());
  }

  // Data lines: exactly N.
  const std::size_t expected = static_cast<std::size_t>(profile.number_of_points);
  const std::size_t found = lines.size() - first_data_line;
  if (found < expected) {
    Refuse(where, path, 0, "expected " + std::to_string(expected) + " data lines, found " +
                               std::to_string(found) + " (truncated file)");
  }
  if (found > expected) {
    Refuse(where, path, first_data_line + expected + 1,
           "unexpected line after the " + std::to_string(expected) + " data lines");
  }

  // Checksum of the data block (all bytes from the first data line on).
  const std::size_t data_begin = lines[first_data_line].first;
  const std::string checksum =
      FormatChecksum(Fnv1a64(content.data() + data_begin, content.size() - data_begin));
  if (text("data_checksum_fnv1a64").size() != kChecksumDigits ||
      text("data_checksum_fnv1a64") != checksum) {
    Refuse(where, path, header["data_checksum_fnv1a64"].line,
           "the data do not match their checksum: header '" + text("data_checksum_fnv1a64") +
               "', data '" + checksum + "' (corrupted file)");
  }

  std::vector<double>* const columns[kNumberOfColumns] = {&profile.r_m,
                                                          &profile.d_density_kg_per_m3,
                                                          &profile.d_velocity_m_per_s,
                                                          &profile.d_pressure_pa,
                                                          &profile.equilibrium_density_kg_per_m3,
                                                          &profile.equilibrium_velocity_m_per_s,
                                                          &profile.equilibrium_pressure_pa};
  for (std::vector<double>* column : columns) column->resize(expected);
  for (std::size_t k = 0; k < expected; ++k) {
    const std::size_t line_index = first_data_line + k;
    const std::string line = content.substr(lines[line_index].first, lines[line_index].second);
    std::size_t begin = 0;
    for (std::size_t column = 0; column < kNumberOfColumns; ++column) {
      const bool last = column + 1 == kNumberOfColumns;
      const std::size_t end = last ? line.size() : line.find(' ', begin);
      if (end == std::string::npos) {
        Refuse(where, path, line_index + 1,
               "expected " + std::to_string(kNumberOfColumns) + " numbers, found " +
                   std::to_string(column + 1) + " (truncated line?)");
      }
      const std::string token = line.substr(begin, end - begin);
      if (!ParseDouble(token, &(*columns[column])[k])) {
        Refuse(where, path, line_index + 1,
               "column " + std::to_string(column + 1) + " is not a finite decimal number: '" +
                   token + "'");
      }
      begin = end + 1;
    }
  }

  try {
    ValidateResponseProfile(profile);
  } catch (const ReferenceError& error) {
    Refuse(where, path, 0, std::string("inconsistent content: ") + error.what());
  }
  return profile;
}

}  // namespace AMPS::MHD::Reference::Radial
