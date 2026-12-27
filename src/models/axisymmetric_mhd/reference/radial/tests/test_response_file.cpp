// test_response_file.cpp -- writer and reader of the response text file
// (test (f)).
//
// Usage: test_response_file <scratch directory>
//
// Checks:
//   * round trip: a response written and read back is equal bit for bit, for
//     the three equilibria;
//   * layout: header of key=value lines, one line of seven numbers per point,
//     every number with exactly 17 significant digits;
//   * every truncation of a valid file is refused (cut at each of a set of
//     byte positions that covers the header, the data and the last line);
//   * malformed files are refused: missing, repeated and unknown keys, bad
//     numbers, wrong number of lines or columns, altered data (checksum),
//     altered parameters (inconsistent derived values or equilibrium
//     columns), wrong line ends;
//   * the checksum is the documented FNV-1a hash (recomputed here), and files
//     whose data were altered and whose checksum was recomputed to match are
//     still refused when a line, a radius or an equilibrium value is wrong;
//   * the writer refuses an inconsistent profile and an unwritable path.

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "amps_mhd_reference_radial/response_file.hpp"
#include "amps_mhd_reference_radial/solver.hpp"
#include "radial_test_support.hpp"

namespace radial = AMPS::MHD::Reference::Radial;
namespace rt = amhd_radial_test;
using AMPS::MHD::Reference::ErrorKind;
using AMPS::MHD::Reference::ReferenceError;

namespace {

/// Number of header lines of the format (keys of response_file.hpp).
constexpr std::size_t kHeaderLines = 25;

std::string ReadAll(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream buffer;
  buffer << in.rdbuf();
  return buffer.str();
}

void WriteAll(const std::string& path, const std::string& content) {
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  out << content;
}

/// Bitwise equality of two arrays of binary64 numbers.
bool SameBits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() &&
         (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

bool SameBits(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }

bool SameProfile(const radial::ResponseProfile& a, const radial::ResponseProfile& b) {
  const radial::Parameters& p = a.parameters;
  const radial::Parameters& q = b.parameters;
  return p.equilibrium == q.equilibrium && SameBits(p.solar_radius_m, q.solar_radius_m) &&
         SameBits(p.gm_m3_per_s2, q.gm_m3_per_s2) && SameBits(p.gamma, q.gamma) &&
         SameBits(p.r0_m, q.r0_m) && SameBits(p.rho0_kg_per_m3, q.rho0_kg_per_m3) &&
         SameBits(p.u0_m_per_s, q.u0_m_per_s) &&
         SameBits(p.uniform_pressure_pa, q.uniform_pressure_pa) &&
         SameBits(p.pulse_relative_amplitude, q.pulse_relative_amplitude) &&
         SameBits(p.pulse_half_width_m, q.pulse_half_width_m) &&
         SameBits(p.pulse_centre_m, q.pulse_centre_m) && SameBits(p.r_min_m, q.r_min_m) &&
         SameBits(p.r_max_m, q.r_max_m) && a.number_of_points == b.number_of_points &&
         SameBits(a.courant_number, b.courant_number) &&
         SameBits(a.final_time_s, b.final_time_s) && a.number_of_steps == b.number_of_steps &&
         SameBits(a.time_step_s, b.time_step_s) &&
         SameBits(a.filter_strength, b.filter_strength) && SameBits(a.r_m, b.r_m) &&
         SameBits(a.d_density_kg_per_m3, b.d_density_kg_per_m3) &&
         SameBits(a.d_velocity_m_per_s, b.d_velocity_m_per_s) &&
         SameBits(a.d_pressure_pa, b.d_pressure_pa) &&
         SameBits(a.equilibrium_density_kg_per_m3, b.equilibrium_density_kg_per_m3) &&
         SameBits(a.equilibrium_velocity_m_per_s, b.equilibrium_velocity_m_per_s) &&
         SameBits(a.equilibrium_pressure_pa, b.equilibrium_pressure_pa);
}

/// True if reading `path` is refused with kIo.
bool Refused(const std::string& path, std::string* message = nullptr) {
  try {
    radial::ReadResponseFile(path);
  } catch (const ReferenceError& error) {
    if (message != nullptr) *message = error.what();
    return error.kind() == ErrorKind::kIo;
  }
  if (message != nullptr) *message = "the file was accepted";
  return false;
}

/// Writes `content` to a scratch file and checks that the reader refuses it.
void ExpectRefusal(const std::string& scratch, const std::string& content,
                   const std::string& name) {
  const std::string path = scratch + "/malformed.txt";
  WriteAll(path, content);
  std::string message;
  const bool refused = Refused(path, &message);
  rt::Check(refused, name, "refusal: " + message);
}

/// `content` with the first occurrence of `from` replaced by `to`.  If `from`
/// does not occur (or is empty) the valid content is returned unchanged, so
/// that the refusal check that uses it fails visibly.
std::string Replaced(const std::string& content, const std::string& from, const std::string& to) {
  const std::size_t position = from.empty() ? std::string::npos : content.find(from);
  if (position == std::string::npos) return content;
  std::string result = content;
  result.replace(position, from.size(), to);
  return result;
}

/// The line of `content` that starts with `prefix`, with its line feed.
std::string LineStartingWith(const std::string& content, const std::string& prefix) {
  const std::size_t begin = content.find(prefix);
  if (begin == std::string::npos) return std::string();
  return content.substr(begin, content.find('\n', begin) - begin + 1);
}

/// Key of the checksum line, the last line of the header.
constexpr char kChecksumKey[] = "data_checksum_fnv1a64=";

/// 64-bit FNV-1a hash, written from its definition (independent of the
/// library): start from the offset basis, for every byte xor then multiply
/// by the prime.
std::string TestChecksum(const std::string& bytes) {
  std::uint64_t hash = 14695981039346656037ULL;
  for (const char c : bytes) {
    hash ^= static_cast<unsigned char>(c);
    hash *= 1099511628211ULL;
  }
  char buffer[32];
  std::snprintf(buffer, sizeof(buffer), "%016llx", static_cast<unsigned long long>(hash));
  return buffer;
}

/// Offset of the first data byte (the byte after the checksum line).
std::size_t DataBegin(const std::string& content) {
  return content.find('\n', content.find(kChecksumKey)) + 1;
}

/// `content` with the checksum of its header replaced by the checksum of its
/// present data lines: an altered file that passes the checksum test.
std::string WithMatchingChecksum(const std::string& content) {
  const std::size_t key = content.find(kChecksumKey);
  const std::size_t data = DataBegin(content);
  return content.substr(0, key) + kChecksumKey + TestChecksum(content.substr(data)) + "\n" +
         content.substr(data);
}

/// True if `token` is a number with exactly 17 significant digits in the
/// form [-]d.dddddddddddddddde[+-]dd.
bool HasSeventeenDigits(const std::string& token) {
  std::size_t i = 0;
  if (i < token.size() && token[i] == '-') ++i;
  if (token.size() < i + 22) return false;
  if (token[i] < '0' || token[i] > '9' || token[i + 1] != '.') return false;
  for (std::size_t k = i + 2; k < i + 18; ++k) {
    if (token[k] < '0' || token[k] > '9') return false;
  }
  return token[i + 18] == 'e' && (token[i + 19] == '+' || token[i + 19] == '-');
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <scratch directory>\n", argv[0]);
    return 2;
  }
  const std::string scratch = argv[1];

  // --- round trip for the three equilibria ---------------------------------
  radial::RunControl control;
  control.number_of_points = 65;
  control.final_time_s = 2000.0;
  std::string wind_content;
  radial::ResponseProfile wind_profile;
  for (const radial::Parameters& q :
       {radial::WindParameters(), radial::StaticParameters(), radial::UniformParameters()}) {
    const std::string name = radial::ToString(q.equilibrium);
    const radial::ResponseProfile written = radial::Response(q, control);
    const std::string path = scratch + "/round_trip_" + name + ".txt";
    radial::WriteResponseFile(path, written);
    const radial::ResponseProfile read = radial::ReadResponseFile(path);
    rt::Check(SameProfile(written, read),
              name + ": a response written and read back is equal bit for bit");
    // Writing what was read gives the same bytes.
    const std::string again = scratch + "/round_trip_again.txt";
    radial::WriteResponseFile(again, read);
    rt::Check(ReadAll(path) == ReadAll(again) && !ReadAll(path).empty(),
              name + ": writing the profile that was read reproduces the file byte for byte");
    if (q.equilibrium == radial::Equilibrium::kWind) {
      wind_content = ReadAll(path);
      wind_profile = written;
    }
  }

  // --- layout ---------------------------------------------------------------
  {
    std::vector<std::string> lines;
    std::istringstream stream(wind_content);
    for (std::string line; std::getline(stream, line);) lines.push_back(line);
    const std::size_t points = static_cast<std::size_t>(control.number_of_points);
    rt::Check(lines.size() == kHeaderLines + points,
              "the file has 25 header lines and one line per point",
              std::to_string(lines.size()) + " lines");
    bool header_ok = lines.size() > kHeaderLines;
    for (std::size_t i = 0; header_ok && i < kHeaderLines; ++i) {
      header_ok = lines[i].find('=') != std::string::npos && lines[i].find('=') > 0;
    }
    rt::Check(header_ok, "every header line is key=value");
    bool data_ok = lines.size() == kHeaderLines + points;
    for (std::size_t i = kHeaderLines; data_ok && i < lines.size(); ++i) {
      std::istringstream row(lines[i]);
      int count = 0;
      for (std::string token; row >> token; ++count) data_ok = data_ok && HasSeventeenDigits(token);
      data_ok = data_ok && count == 7 && lines[i].find('=') == std::string::npos;
    }
    rt::Check(data_ok, "every data line holds seven numbers of exactly 17 significant digits");
    rt::Check(wind_content.find("\nequilibrium=wind\n") != std::string::npos &&
                  wind_content.find("\nnumber_of_points=65\n") != std::string::npos &&
                  wind_content.find("\nfilter_strength=0.0000000000000000e+00\n") !=
                      std::string::npos &&
                  wind_content.find("\nr_min_m=1.7392500000000000e+09\n") != std::string::npos &&
                  wind_content.find("\nfinal_time_s=2.0000000000000000e+03\n") !=
                      std::string::npos &&
                  wind_content.find("\ngm_m3_per_s2=1.3271244000000000e+20\n") !=
                      std::string::npos,
              "the header carries the equilibrium, the constants, the grid and the filter "
              "strength");
    bool every_key = true;
    for (const char* key :
         {"format=", "format_version=", "equilibrium=", "solar_radius_m=", "gm_m3_per_s2=",
          "gamma=", "r0_m=", "rho0_kg_per_m3=", "u0_m_per_s=", "uniform_pressure_pa=",
          "reference_pressure_pa=", "heating_amplitude_w_per_m3=", "pulse_relative_amplitude=",
          "pulse_half_width_m=", "pulse_centre_m=", "r_min_m=", "r_max_m=", "number_of_points=",
          "courant_number=", "number_of_steps=", "time_step_s=", "final_time_s=",
          "filter_strength=", "columns=", "data_checksum_fnv1a64="}) {
      every_key = every_key && !LineStartingWith(wind_content, key).empty();
    }
    rt::Check(every_key, "all 25 header keys are present");
  }

  // --- truncated files ------------------------------------------------------
  {
    const std::string path = scratch + "/truncated.txt";
    const std::size_t size = wind_content.size();
    const std::size_t header_end = wind_content.find("data_checksum_fnv1a64=");
    const std::size_t data_begin = wind_content.find('\n', header_end) + 1;
    const std::size_t last_line = wind_content.rfind('\n', size - 2) + 1;
    struct Cut {
      std::size_t length;
      const char* what;
    };
    const Cut cuts[] = {{0, "empty file"},
                        {40, "cut inside the header"},
                        {header_end, "cut before the last header line"},
                        {data_begin, "header only, no data"},
                        {data_begin + 300, "cut inside a data line"},
                        {last_line, "last data line missing"},
                        {last_line + 30, "cut inside the last data line"},
                        {size - 4, "last number shortened by three digits"},
                        {size - 1, "only the final line feed missing"}};
    for (const Cut& cut : cuts) {
      WriteAll(path, wind_content.substr(0, cut.length));
      std::string message;
      const bool refused = Refused(path, &message);
      rt::Check(refused, std::string("truncated file is refused: ") + cut.what,
                "refusal: " + message);
    }
    // Every 53rd length from 1 byte to the full size minus one.
    int accepted = 0, tried = 0;
    for (std::size_t length = 1; length < size; length += 53) {
      WriteAll(path, wind_content.substr(0, length));
      ++tried;
      if (!Refused(path)) ++accepted;
    }
    rt::Check(accepted == 0, "no truncated file is accepted",
              std::to_string(tried) + " truncation lengths tried, " + std::to_string(accepted) +
                  " accepted");
    rt::Check(!Refused(scratch + "/round_trip_wind.txt"), "the complete file is accepted");
  }

  // --- malformed files ------------------------------------------------------
  {
    const std::string gamma_line = LineStartingWith(wind_content, "gamma=");
    const std::string points_line = LineStartingWith(wind_content, "number_of_points=");
    const std::size_t last_line_begin = wind_content.rfind('\n', wind_content.size() - 2) + 1;
    const std::string last_line = wind_content.substr(last_line_begin);
    const std::string head = wind_content.substr(0, last_line_begin);

    ExpectRefusal(scratch, Replaced(wind_content, gamma_line, ""), "missing header key is refused");
    ExpectRefusal(scratch, Replaced(wind_content, gamma_line, gamma_line + gamma_line),
                  "repeated header key is refused");
    ExpectRefusal(scratch, Replaced(wind_content, gamma_line, gamma_line + "comment=none\n"),
                  "unknown header key is refused");
    ExpectRefusal(scratch, Replaced(wind_content, gamma_line, "Gamma=1.6666666666666667e+00\n"),
                  "malformed header key is refused");
    ExpectRefusal(scratch, Replaced(wind_content, gamma_line, "gamma=five thirds\n"),
                  "header value that is not a number is refused");
    ExpectRefusal(scratch, Replaced(wind_content, gamma_line, "gamma=nan\n"),
                  "header value nan is refused");
    ExpectRefusal(scratch, Replaced(wind_content, gamma_line, "gamma=1.6666666666666667e+00 \n"),
                  "header number followed by a blank is refused");
    ExpectRefusal(scratch, Replaced(wind_content, points_line, "number_of_points=65.0\n"),
                  "number of points that is not an integer is refused");
    ExpectRefusal(scratch, Replaced(wind_content, points_line, "number_of_points=64\n"),
                  "more data lines than number_of_points are refused");
    ExpectRefusal(scratch, Replaced(wind_content, points_line, "number_of_points=66\n"),
                  "fewer data lines than number_of_points are refused");
    ExpectRefusal(scratch, Replaced(wind_content, "format=amhd_reference_radial_response",
                                    "format=something_else"),
                  "another format name is refused");
    ExpectRefusal(scratch, Replaced(wind_content, "format_version=1\n", "format_version=2\n"),
                  "another format version is refused");
    ExpectRefusal(scratch, Replaced(wind_content, "columns=r_m d_rho", "columns=r_m d_p"),
                  "another column list is refused");
    ExpectRefusal(scratch, wind_content + last_line, "an extra data line is refused");
    ExpectRefusal(scratch, wind_content + "\n", "a blank line at the end is refused");
    ExpectRefusal(scratch, head + last_line.substr(0, last_line.rfind(' ')) + "\n",
                  "a data line with six numbers is refused");
    ExpectRefusal(scratch, head + last_line.substr(0, last_line.size() - 1) + " 0\n",
                  "a data line with eight numbers is refused");

    // The same and further defects with a checksum recomputed to match, so
    // that the checks behind the checksum are reached.
    rt::Check(LineStartingWith(wind_content, kChecksumKey) ==
                  kChecksumKey + TestChecksum(wind_content.substr(DataBegin(wind_content))) + "\n",
              "the header checksum is the FNV-1a hash of the data lines");
    rt::Check(WithMatchingChecksum(wind_content) == wind_content,
              "recomputing the checksum of the valid file changes nothing");
    ExpectRefusal(scratch,
                  WithMatchingChecksum(head + last_line.substr(0, last_line.rfind(' ')) + "\n"),
                  "six numbers in a line, matching checksum: refused");
    ExpectRefusal(scratch,
                  WithMatchingChecksum(head + last_line.substr(0, last_line.size() - 1) + " 0\n"),
                  "eight numbers in a line, matching checksum: refused");
    ExpectRefusal(scratch,
                  WithMatchingChecksum(head + last_line.substr(0, last_line.rfind(' ')) +
                                       " inf\n"),
                  "a number that is not finite, matching checksum: refused");
    ExpectRefusal(scratch,
                  WithMatchingChecksum(head + last_line.substr(0, last_line.rfind(' ')) +
                                       "  1.0\n"),
                  "two blanks between numbers, matching checksum: refused");
    {
      std::string altered = wind_content;
      char& digit = altered[last_line_begin + 5];  // mantissa of the radius
      digit = digit == '7' ? '8' : '7';
      ExpectRefusal(scratch, WithMatchingChecksum(altered),
                    "an altered radius, matching checksum: refused (not the uniform grid)");
    }
    {
      // Last number of the last line: the equilibrium pressure at r_max.
      std::string altered = wind_content;
      char& digit = altered[last_line_begin + last_line.rfind(' ') + 4];
      digit = digit == '7' ? '8' : '7';
      ExpectRefusal(scratch, WithMatchingChecksum(altered),
                    "an altered equilibrium value, matching checksum: refused");
    }
    {
      // Change one digit of the mantissa of the first number of the last line.
      std::string altered = wind_content;
      char& digit = altered[last_line_begin + 5];
      digit = digit == '7' ? '8' : '7';
      ExpectRefusal(scratch, altered, "one altered digit in the data is refused (checksum)");
    }
    {
      std::string crlf;
      for (const char c : wind_content) crlf += c == '\n' ? std::string("\r\n") : std::string(1, c);
      ExpectRefusal(scratch, crlf, "CR LF line ends are refused");
    }
    ExpectRefusal(scratch, Replaced(wind_content, "equilibrium=wind", "equilibrium=static"),
                  "another equilibrium name than the one of the data is refused");
    ExpectRefusal(scratch, Replaced(wind_content, "equilibrium=wind", "equilibrium=gale"),
                  "unknown equilibrium name is refused");
    ExpectRefusal(scratch,
                  Replaced(wind_content, LineStartingWith(wind_content, "rho0_kg_per_m3="),
                           "rho0_kg_per_m3=2.0000000000000000e-14\n"),
                  "a changed parameter is refused (derived values and equilibrium columns)");
    ExpectRefusal(scratch,
                  Replaced(wind_content, LineStartingWith(wind_content, "filter_strength="),
                           "filter_strength=1.0000000000000000e-02\n"),
                  "a file that claims a filter is refused");
    std::string message;
    const bool missing_refused = Refused(scratch + "/no_such_file.txt", &message);
    rt::Check(missing_refused, "a missing file is refused", "refusal: " + message);
  }

  // --- writer ---------------------------------------------------------------
  {
    radial::ResponseProfile bad = wind_profile;
    bad.d_pressure_pa.pop_back();
    RADIAL_EXPECT_THROW(radial::WriteResponseFile(scratch + "/never_written.txt", bad),
                        ErrorKind::kIo, "the writer refuses an inconsistent profile");
    rt::Check(ReadAll(scratch + "/never_written.txt").empty(),
              "nothing is written for a refused profile");
    RADIAL_EXPECT_THROW(
        radial::WriteResponseFile(scratch + "/no_such_directory/response.txt", wind_profile),
        ErrorKind::kIo, "the writer reports a path that cannot be opened");
  }

  return rt::Finish("amhd_reference.radial.response_file");
}
