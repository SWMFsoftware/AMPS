// test_program.cpp -- the command-line program amhd-radial-pulse.
//
// Usage: test_program <path of amhd-radial-pulse> <scratch directory>
//
// Checks:
//   * usage errors (no argument, unknown, repeated, missing or malformed
//     arguments, an equilibrium other than wind or static) end with status 2
//     and write no file;
//   * a valid call ends with status 0 and its file, read back, is equal bit
//     for bit to the response computed by the library with the same
//     arguments; the optional arguments have the documented defaults;
//   * a failed write ends with status 1.

#include <sys/wait.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "amps_mhd_reference_radial/response_file.hpp"
#include "amps_mhd_reference_radial/solver.hpp"
#include "radial_test_support.hpp"

namespace radial = AMPS::MHD::Reference::Radial;
namespace rt = amhd_radial_test;

namespace {

std::string g_program;  // path of amhd-radial-pulse
std::string g_scratch;  // scratch directory

/// Single-quoted shell word.
std::string Quote(const std::string& text) {
  std::string quoted = "'";
  for (const char c : text) quoted += c == '\'' ? std::string("'\\''") : std::string(1, c);
  return quoted + "'";
}

/// Runs the program with the given arguments; standard output and error go
/// to <scratch>/program.log.  Returns the exit status, or -1 if the program
/// did not end normally.
int RunProgram(const std::string& arguments) {
  const std::string command = Quote(g_program) + " " + arguments + " > " +
                              Quote(g_scratch + "/program.log") + " 2>&1";
  const int status = std::system(command.c_str());
  if (status == -1 || !WIFEXITED(status)) return -1;
  return WEXITSTATUS(status);
}

std::string ReadAll(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream buffer;
  buffer << in.rdbuf();
  return buffer.str();
}

bool Exists(const std::string& path) { return std::ifstream(path).good(); }

void ExpectStatus(const std::string& arguments, int expected, const std::string& name) {
  const int status = RunProgram(arguments);
  rt::Check(status == expected, name,
            "exit status " + std::to_string(status) + ", expected " + std::to_string(expected));
}

bool SameBits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() && !a.empty() &&
         std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
}

bool SameResponse(const radial::ResponseProfile& a, const radial::ResponseProfile& b) {
  return a.parameters.equilibrium == b.parameters.equilibrium &&
         a.number_of_points == b.number_of_points && a.number_of_steps == b.number_of_steps &&
         a.courant_number == b.courant_number && a.final_time_s == b.final_time_s &&
         a.time_step_s == b.time_step_s && SameBits(a.r_m, b.r_m) &&
         SameBits(a.d_density_kg_per_m3, b.d_density_kg_per_m3) &&
         SameBits(a.d_velocity_m_per_s, b.d_velocity_m_per_s) &&
         SameBits(a.d_pressure_pa, b.d_pressure_pa) &&
         SameBits(a.equilibrium_density_kg_per_m3, b.equilibrium_density_kg_per_m3) &&
         SameBits(a.equilibrium_velocity_m_per_s, b.equilibrium_velocity_m_per_s) &&
         SameBits(a.equilibrium_pressure_pa, b.equilibrium_pressure_pa);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <path of amhd-radial-pulse> <scratch directory>\n", argv[0]);
    return 2;
  }
  g_program = argv[1];
  g_scratch = argv[2];
  const std::string unused = g_scratch + "/program_unused.txt";
  const std::string out = Quote(unused);
  std::remove(unused.c_str());

  // --- usage errors: status 2 ----------------------------------------------
  ExpectStatus("", 2, "no arguments: usage error");
  rt::Check(ReadAll(g_scratch + "/program.log").find("usage:") != std::string::npos,
            "a usage error prints the usage text");
  ExpectStatus("--bogus 1 --equilibrium wind --points 65 --output " + out, 2,
               "unknown argument: usage error");
  ExpectStatus("--equilibrium uniform --points 65 --output " + out, 2,
               "equilibrium other than wind or static: usage error");
  ExpectStatus("--equilibrium wind --output " + out + " --points", 2,
               "argument without its value: usage error");
  ExpectStatus("--equilibrium wind --points sixty --output " + out, 2,
               "points that are not a number: usage error");
  ExpectStatus("--equilibrium wind --points 65.5 --output " + out, 2,
               "points that are not an integer: usage error");
  ExpectStatus("--equilibrium wind --points 5 --output " + out, 2,
               "too few points: usage error");
  ExpectStatus("--equilibrium wind --points 65 --output " + out + " --cfl 3", 2,
               "Courant number above the limit: usage error");
  ExpectStatus("--equilibrium wind --points 65 --output " + out + " --cfl 0", 2,
               "Courant number 0: usage error");
  ExpectStatus("--equilibrium wind --points 65 --output " + out + " --final-time -1", 2,
               "negative final time: usage error");
  ExpectStatus("--equilibrium wind --points 65 --output " + out + " --final-time soon", 2,
               "final time that is not a number: usage error");
  ExpectStatus("--equilibrium wind --equilibrium static --points 65 --output " + out, 2,
               "argument given twice: usage error");
  ExpectStatus("--equilibrium wind --points 65", 2, "missing --output: usage error");
  ExpectStatus("--points 65 --output " + out, 2, "missing --equilibrium: usage error");
  ExpectStatus("--equilibrium wind --output " + out, 2, "missing --points: usage error");
  rt::Check(!Exists(unused), "no file is written after a usage error");

  // --- help ------------------------------------------------------------------
  ExpectStatus("--help", 0, "--help: status 0");
  rt::Check(ReadAll(g_scratch + "/program.log").find("--equilibrium") != std::string::npos,
            "--help prints the usage text");

  // --- valid calls -----------------------------------------------------------
  {
    const std::string path = g_scratch + "/program_wind.txt";
    std::remove(path.c_str());
    ExpectStatus("--equilibrium wind --points 65 --final-time 1500 --cfl 0.4 --output " +
                     Quote(path),
                 0, "wind, 65 points, final time 1500 s, Courant number 0.4: status 0");
    radial::RunControl control;
    control.number_of_points = 65;
    control.final_time_s = 1500.0;
    control.courant_number = 0.4;
    bool same = false;
    std::string detail;
    try {
      same = SameResponse(radial::ReadResponseFile(path),
                          radial::Response(radial::WindParameters(), control));
    } catch (const std::exception& error) {
      detail = error.what();
    }
    rt::Check(same, "the file of the program equals the library's response bit for bit", detail);
  }
  {
    const std::string path = g_scratch + "/program_static.txt";
    std::remove(path.c_str());
    ExpectStatus("--output " + Quote(path) + " --points 65 --equilibrium static", 0,
                 "static, 65 points, default final time and Courant number: status 0");
    radial::RunControl control;  // defaults: 10800 s, Courant number 0.5
    control.number_of_points = 65;
    bool same = false, defaults = false;
    std::string detail;
    try {
      const radial::ResponseProfile read = radial::ReadResponseFile(path);
      same = SameResponse(read, radial::Response(radial::StaticParameters(), control));
      defaults = read.final_time_s == 10800.0 && read.courant_number == 0.5 &&
                 read.parameters.pulse_centre_m == 20.0 * 6.957e8 &&
                 read.parameters.pulse_relative_amplitude == 1.0e-3;
    } catch (const std::exception& error) {
      detail = error.what();
    }
    rt::Check(same, "the static file equals the library's response bit for bit", detail);
    rt::Check(defaults, "defaults: final time 10800 s, Courant number 0.5, production pulse");
  }

  // --- failed write: status 1 ------------------------------------------------
  ExpectStatus("--equilibrium static --points 65 --final-time 100 --output " +
                   Quote(g_scratch + "/no_such_directory/response.txt"),
               1, "output path that cannot be opened: status 1");
  rt::Check(ReadAll(g_scratch + "/program.log").find("FAILED") != std::string::npos,
            "a failure is reported on standard error");

  return rt::Finish("amhd_reference.radial.program");
}
