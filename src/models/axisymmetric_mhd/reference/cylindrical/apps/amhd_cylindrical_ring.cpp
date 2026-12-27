// amhd-cylindrical-ring -- command-line driver of the independent cylindrical
// reference for the magnetic-ring-1 problem (proposal v3, Section 12 item 2,
// Appendix B2).  See README.md.
//
// Exit codes
//   0  run completed, output written, every self-consistency check passed
//   1  usage or configuration error (nothing run, nothing written)
//   2  ReferenceError or other failure during the run or while writing
//      (no output; treat the reference as unavailable)
//   3  output written, but at least one self-consistency check exceeded its
//      tolerance (the file is kept for diagnosis and says which)

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>
#include <vector>

#include "amps_mhd_reference_cylindrical/ring_io.hpp"
#include "amps_mhd_reference_cylindrical/ring_problem.hpp"

#ifndef AMHD_CYLINDRICAL_SOURCE_DIGEST
#define AMHD_CYLINDRICAL_SOURCE_DIGEST "unknown"
#endif
#ifndef AMHD_CYLINDRICAL_GIT_REVISION
#define AMHD_CYLINDRICAL_GIT_REVISION "unknown"
#endif

namespace ref = AMPS::MHD::Reference;
namespace cyl = AMPS::MHD::Reference::Cylindrical;

namespace {

void Usage(std::FILE* out) {
  const cyl::RingConfig d;
  std::fprintf(out,
      "usage: amhd-cylindrical-ring --output FILE [options]\n"
      "  --cells-per-r0 N   uniform cells per r0 in R and z (%d); cell edges must\n"
      "                     coincide with the 32 x 32 bins, i.e. N a multiple of 64\n"
      "                     for the default domain\n"
      "  --r-min X          inner domain radius in units of r0 (%g)\n"
      "  --r-max X          outer domain radius in units of r0 (%g)\n"
      "  --z-min X          lower domain bound in units of r0 (%g)\n"
      "  --z-max X          upper domain bound in units of r0 (%g)\n"
      "  --cfl C            dt*alpha0*(1/dr+1/dz) in (0,1] (%g)\n"
      "  --steps N          number of equal time steps; 0 = from --cfl (0)\n"
      "  --amplitude A      relative overpressure of the ring; the fixture value is\n"
      "                     %g, other values are diagnostics and are labelled so\n"
      "  --overwrite        replace an existing output file\n"
      "  --progress         progress lines on stderr\n"
      "The physical constants are those of magnetic-ring-1 (Appendix B2).\n",
      d.cells_per_r0, d.r_min, d.r_max, d.z_min, d.z_max, d.cfl, d.amplitude);
}

bool ParseDouble(const std::string& s, double& v) {
  char* end = nullptr;
  v = std::strtod(s.c_str(), &end);
  return end != s.c_str() && *end == '\0' && std::isfinite(v);
}

bool ParseInt(const std::string& s, std::int64_t& v) {
  char* end = nullptr;
  const long long x = std::strtoll(s.c_str(), &end, 10);
  if (end == s.c_str() || *end != '\0') return false;
  v = static_cast<std::int64_t>(x);
  return true;
}

}  // namespace

int main(int argc, char** argv) {
  cyl::RingConfig cfg;
  std::string output;
  bool overwrite = false;

  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    std::string v;
    auto value = [&]() -> bool {
      if (i + 1 >= argc) {
        std::fprintf(stderr, "error: option %s needs a value\n", a.c_str());
        return false;
      }
      v = argv[++i];
      return true;
    };
    auto need_double = [&](double& target) -> bool {
      if (!value()) return false;
      double d = 0.0;
      if (!ParseDouble(v, d)) {
        std::fprintf(stderr, "error: %s expects a finite number, got '%s'\n", a.c_str(),
                     v.c_str());
        return false;
      }
      target = d;
      return true;
    };
    auto need_int = [&](std::int64_t& target) -> bool {
      if (!value()) return false;
      std::int64_t n = 0;
      if (!ParseInt(v, n)) {
        std::fprintf(stderr, "error: %s expects an integer, got '%s'\n", a.c_str(), v.c_str());
        return false;
      }
      target = n;
      return true;
    };
    bool ok = true;
    std::int64_t n = 0;
    if (a == "--output") {
      ok = value();
      if (ok) output = v;
    } else if (a == "--cells-per-r0") {
      ok = need_int(n);
      if (ok && (n < 1 || n > 1000000)) {
        std::fprintf(stderr, "error: --cells-per-r0 out of range\n");
        ok = false;
      }
      if (ok) cfg.cells_per_r0 = static_cast<int>(n);
    } else if (a == "--r-min") {
      ok = need_double(cfg.r_min);
    } else if (a == "--r-max") {
      ok = need_double(cfg.r_max);
    } else if (a == "--z-min") {
      ok = need_double(cfg.z_min);
    } else if (a == "--z-max") {
      ok = need_double(cfg.z_max);
    } else if (a == "--cfl") {
      ok = need_double(cfg.cfl);
    } else if (a == "--steps") {
      ok = need_int(n);
      if (ok) cfg.steps = n;
    } else if (a == "--amplitude") {
      ok = need_double(cfg.amplitude);
    } else if (a == "--overwrite") {
      overwrite = true;
    } else if (a == "--progress") {
      cfg.progress = true;
    } else if (a == "--help" || a == "-h") {
      Usage(stdout);
      return 0;
    } else {
      std::fprintf(stderr, "error: unknown option '%s'\n", a.c_str());
      ok = false;
    }
    if (!ok) {
      Usage(stderr);
      return 1;
    }
  }
  if (output.empty()) {
    std::fprintf(stderr, "error: --output is required\n");
    Usage(stderr);
    return 1;
  }
  // Refuse early, before a long run, if the result could not be written.
  if (!overwrite) {
    if (std::FILE* f = std::fopen(output.c_str(), "r")) {
      std::fclose(f);
      std::fprintf(stderr,
                   "error: refusing to overwrite existing result '%s' (pass --overwrite "
                   "to replace it explicitly)\n",
                   output.c_str());
      return 1;
    }
  }
  // Configuration errors (bad numbers, misaligned mesh) are usage errors.
  try {
    cyl::MakeRingGrid(cfg);
  } catch (const ref::ReferenceError& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }

  std::vector<cyl::MetadataEntry> build = {
      {"source_sha256", AMHD_CYLINDRICAL_SOURCE_DIGEST},
      {"source_git_head", AMHD_CYLINDRICAL_GIT_REVISION},
      {"compiler", __VERSION__},
  };
  std::string cmd;
  for (int i = 0; i < argc; ++i) cmd += (i ? " " : "") + std::string(argv[i]);
  build.push_back({"command", cmd});

  cyl::RingResult result;
  try {
    result = cyl::RunRing(cfg);
    cyl::WriteRingFile(output, cyl::DescribeRingRun(cfg, result, build), result, overwrite);
  } catch (const ref::ReferenceError& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return 2;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return 2;
  }

  std::printf("amhd-cylindrical-ring: cells_per_r0=%d nr=%d nz=%d steps=%lld dt_s=%.6e "
              "wall_time_s=%.2f output=%s\n",
              cfg.cells_per_r0, result.grid.nr, result.grid.nz,
              static_cast<long long>(result.steps), result.dt_s, result.wall_time_s,
              output.c_str());
  struct Item {
    const char* name;
    double value;
    double limit;
  };
  const Item items[] = {
      {"max_rel_divergence", result.max_rel_divergence, result.divergence_tolerance},
      {"mass_budget_rel", result.mass_budget_rel, result.roundoff_tolerance},
      {"z_momentum_budget_rel", result.z_momentum_budget_rel, result.roundoff_tolerance},
      {"r_momentum_budget_rel", result.r_momentum_budget_rel, result.roundoff_tolerance},
      {"energy_budget_rel", result.energy_budget_rel, result.roundoff_tolerance},
      {"boundary_max_rel_perturbation", result.boundary_max_rel_perturbation,
       result.boundary_tolerance},
      {"initial_window_dp_rel_error", result.initial_window_dp_rel_error,
       result.initial_bin_operator_tolerance},
  };
  for (const Item& it : items)
    std::printf("  %-32s %.3e (limit %.3e) %s\n", it.name, it.value, it.limit,
                it.value <= it.limit ? "OK" : "EXCEEDED");
  for (int q = 0; q < cyl::kRingQuantities; ++q)
    std::printf("  %-32s %.17g\n", cyl::RingNormKey(q).c_str(),
                result.norm[static_cast<std::size_t>(q)]);
  std::printf("  flank_inner_energy_J (normal -R)   %.17g\n", result.flank_inner.energy_J);
  std::printf("  flank_outer_energy_J (normal +R)   %.17g\n", result.flank_outer.energy_J);
  if (!result.failed_checks.empty()) {
    std::printf("  SELF-CHECKS FAILED:");
    for (const std::string& s : result.failed_checks) std::printf(" %s", s.c_str());
    std::printf("\n");
    return 3;
  }
  std::printf("  self-checks: OK\n");
  return 0;
}
