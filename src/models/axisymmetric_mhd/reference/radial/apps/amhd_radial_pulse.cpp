// amhd-radial-pulse -- computes the response of one of the two production
// equilibria to the pressure pulse and writes it as a self-describing text
// file (layout: amps_mhd_reference_radial/response_file.hpp).
//
//   amhd-radial-pulse --equilibrium wind|static --points N --output FILE
//                     [--final-time S] [--cfl C]
//
//   --equilibrium  background state: wind or static
//   --points       number of uniformly spaced grid points N, both ends of the
//                  domain included (production: 4751; fine grid: 9501)
//   --output       file to write (replaced if it exists)
//   --final-time   time of the response [s], default 10800
//   --cfl          Courant number, default 0.5
//
// Exit status: 0 the file was written; 1 the computation or the write
// failed; 2 usage error (unknown, repeated, missing or malformed argument).

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>

#include "amps_mhd_reference_radial/model.hpp"
#include "amps_mhd_reference_radial/response.hpp"
#include "amps_mhd_reference_radial/response_file.hpp"
#include "amps_mhd_reference_radial/solver.hpp"

namespace radial = AMPS::MHD::Reference::Radial;

namespace {

constexpr int kExitSuccess = 0;
constexpr int kExitFailure = 1;
constexpr int kExitUsage = 2;
/// Largest accepted --points (guards the conversion to int and the memory:
/// one run holds about twenty long double arrays of that length).
constexpr long kMaximumPointsArgument = 100000000L;

void PrintUsage(std::FILE* stream) {
  std::fprintf(stream,
               "usage: amhd-radial-pulse --equilibrium wind|static --points N --output FILE\n"
               "                         [--final-time S] [--cfl C]\n"
               "  --equilibrium  background state: wind or static\n"
               "  --points       number of grid points, both ends included, >= %d\n"
               "                 (production %d, fine %d)\n"
               "  --output       file to write\n"
               "  --final-time   time of the response in seconds (default %g)\n"
               "  --cfl          Courant number, 0 < C <= %g (default %g)\n"
               "exit status: 0 success, 1 computation or write failure, 2 usage error\n",
               radial::kMinimumNumberOfPoints, radial::kProductionNumberOfPoints,
               2 * radial::kProductionNumberOfPoints - 1, radial::kProductionFinalTimeS,
               radial::kMaximumCourantNumber, radial::kProductionCourantNumber);
}

int UsageError(const std::string& message) {
  std::fprintf(stderr, "amhd-radial-pulse: %s\n", message.c_str());
  PrintUsage(stderr);
  return kExitUsage;
}

/// Whole-string decimal integer.
bool ParseInt(const std::string& text, long* value) {
  if (text.empty()) return false;
  char* end = nullptr;
  const long parsed = std::strtol(text.c_str(), &end, 10);
  if (end != text.c_str() + text.size()) return false;
  *value = parsed;
  return true;
}

/// Whole-string finite floating-point number.
bool ParseReal(const std::string& text, double* value) {
  if (text.empty()) return false;
  char* end = nullptr;
  const double parsed = std::strtod(text.c_str(), &end);
  if (end != text.c_str() + text.size() || !std::isfinite(parsed)) return false;
  *value = parsed;
  return true;
}

}  // namespace

int main(int argc, char** argv) {
  std::string equilibrium_name, points_text, output, final_time_text, cfl_text;
  bool have_equilibrium = false, have_points = false, have_output = false;
  bool have_final_time = false, have_cfl = false;

  for (int i = 1; i < argc; ++i) {
    const std::string argument = argv[i];
    if (argument == "--help" || argument == "-h") {
      PrintUsage(stdout);
      return kExitSuccess;
    }
    std::string* target = nullptr;
    bool* seen = nullptr;
    if (argument == "--equilibrium") {
      target = &equilibrium_name;
      seen = &have_equilibrium;
    } else if (argument == "--points") {
      target = &points_text;
      seen = &have_points;
    } else if (argument == "--output") {
      target = &output;
      seen = &have_output;
    } else if (argument == "--final-time") {
      target = &final_time_text;
      seen = &have_final_time;
    } else if (argument == "--cfl") {
      target = &cfl_text;
      seen = &have_cfl;
    } else {
      return UsageError("unknown argument '" + argument + "'");
    }
    if (*seen) return UsageError("argument '" + argument + "' given twice");
    if (i + 1 >= argc) return UsageError("argument '" + argument + "' needs a value");
    *target = argv[++i];
    *seen = true;
  }
  if (!have_equilibrium) return UsageError("--equilibrium is required");
  if (!have_points) return UsageError("--points is required");
  if (!have_output) return UsageError("--output is required");

  radial::Parameters parameters;
  if (equilibrium_name == "wind") {
    parameters = radial::WindParameters();
  } else if (equilibrium_name == "static") {
    parameters = radial::StaticParameters();
  } else {
    return UsageError("--equilibrium must be wind or static, got '" + equilibrium_name + "'");
  }

  radial::RunControl control;
  long points = 0;
  if (!ParseInt(points_text, &points) || points < radial::kMinimumNumberOfPoints ||
      points > kMaximumPointsArgument) {
    return UsageError("--points must be an integer from " +
                      std::to_string(radial::kMinimumNumberOfPoints) + " to " +
                      std::to_string(kMaximumPointsArgument) + ", got '" + points_text + "'");
  }
  control.number_of_points = static_cast<int>(points);
  if (have_final_time &&
      (!ParseReal(final_time_text, &control.final_time_s) || control.final_time_s < 0.0)) {
    return UsageError("--final-time must be a number >= 0, got '" + final_time_text + "'");
  }
  if (have_cfl && (!ParseReal(cfl_text, &control.courant_number) ||
                   !(control.courant_number > 0.0) ||
                   control.courant_number > radial::kMaximumCourantNumber)) {
    return UsageError("--cfl must satisfy 0 < C <= " +
                      std::to_string(radial::kMaximumCourantNumber) + ", got '" + cfl_text + "'");
  }
  if (output.empty()) return UsageError("--output must not be empty");

  try {
    const radial::ResponseProfile profile = radial::Response(parameters, control);
    radial::WriteResponseFile(output, profile);
    std::printf("amhd-radial-pulse: equilibrium=%s points=%d cfl=%.17g final_time_s=%.17g "
                "steps=%lld time_step_s=%.17g\n",
                radial::ToString(parameters.equilibrium), profile.number_of_points,
                profile.courant_number, profile.final_time_s, profile.number_of_steps,
                profile.time_step_s);
    std::printf("amhd-radial-pulse: wrote %s\n", output.c_str());
  } catch (const std::exception& error) {
    std::fprintf(stderr, "amhd-radial-pulse: FAILED: %s\n", error.what());
    return kExitFailure;
  }
  return kExitSuccess;
}
