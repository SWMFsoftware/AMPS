// amhd-lagrangian-piston -- command-line driver of the independent Lagrangian
// piston reference (proposal v3, Section 9.3 items 1-2).  See README.md.
//
// Exit codes
//   0  run completed, output written, both fronts located, all
//      self-consistency checks (budgets, geometry, wall position) within
//      their round-off tolerances
//   1  usage / configuration error (nothing run)
//   2  ReferenceError or other exception during the run (no output written)
//   3  output written, but a front was not located or a self-consistency
//      check exceeded its tolerance (the file is kept for diagnosis)

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <string>
#include <vector>

#include "amps_mhd_reference/lagrangian_piston.hpp"

#ifndef AMHD_REFERENCE_SOURCE_DIGEST
#define AMHD_REFERENCE_SOURCE_DIGEST "unknown"
#endif
#ifndef AMHD_REFERENCE_GIT_REVISION
#define AMHD_REFERENCE_GIT_REVISION "unknown"
#endif

namespace ref = AMPS::MHD::Reference;

namespace {

/// Relative tolerance of the RK-integrated wall face against the analytic
/// displacement x_w(t).  The face integral is Simpson's rule applied to the
/// smooth w(t) between landed stage times (error ~ T_r dt^4 U (pi/T_r)^4/5760,
/// < 1e-9 m for the default ramp at the coarsest level) plus long-double
/// accumulation rounding; 1e-12 of ~2e8 m (0.2 mm) bounds both.
constexpr double kWallPositionRelTolerance = 1.0e-12;

void Usage(std::FILE* out) {
  std::fprintf(out,
      "usage: amhd-lagrangian-piston --output FILE [options]\n"
      "  --intervals-per-2e9 N  uniform mass intervals per initial 2e9 m of ambient gas (25600)\n"
      "  --dt-factor F          time-step factor in (0,1] (1; 0.5 = temporal refinement)\n"
      "  --cfl C                Courant number w.r.t. max Lagrangian wave speed (0.4)\n"
      "  --ramp-s T             sin^2 ramp duration T_r in s; 0 = sudden start (40)\n"
      "  --U V                  final piston speed in m/s (1.4e6)\n"
      "  --gamma G              adiabatic index (5/3)\n"
      "  --rho1 R               ambient density in kg/m^3 (1e-17)\n"
      "  --p1 P                 ambient pressure in Pa (rho1 a1^2/gamma, a1 = 1.4e6 m/s)\n"
      "  --t-end T              final time in s, >= 180 (180)\n"
      "  --domain-m L           initial Lagrangian domain length in m (6e8)\n"
      "  --overwrite            replace an existing output file\n"
      "  --progress             print progress at landing times to stderr\n"
      "Fronts are measured at 135 s and 180 s (Section 9.3 item 3).\n");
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
  ref::LagrangianPistonConfig cfg;
  std::string output;
  bool overwrite = false;
  bool p1_given = false;

  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto value = [&](std::string& out) -> bool {
      if (i + 1 >= argc) {
        std::fprintf(stderr, "error: option %s needs a value\n", a.c_str());
        return false;
      }
      out = argv[++i];
      return true;
    };
    std::string v;
    double d = 0.0;
    std::int64_t n = 0;
    auto need_double = [&](double& target) -> bool {
      if (!value(v)) return false;
      if (!ParseDouble(v, d)) {
        std::fprintf(stderr, "error: %s expects a finite number, got '%s'\n",
                     a.c_str(), v.c_str());
        return false;
      }
      target = d;
      return true;
    };
    bool ok = true;
    if (a == "--output") {
      ok = value(output);
    } else if (a == "--intervals-per-2e9") {
      ok = value(v) && ParseInt(v, n);
      if (ok) cfg.intervals_per_2e9 = n;
      else std::fprintf(stderr, "error: %s expects an integer\n", a.c_str());
    } else if (a == "--dt-factor") {
      ok = need_double(cfg.dt_factor);
    } else if (a == "--cfl") {
      ok = need_double(cfg.cfl);
    } else if (a == "--ramp-s") {
      ok = need_double(cfg.ramp_s);
    } else if (a == "--U") {
      ok = need_double(cfg.piston_speed_m_s);
    } else if (a == "--gamma") {
      ok = need_double(cfg.gamma);
    } else if (a == "--rho1") {
      ok = need_double(cfg.rho1_kg_m3);
    } else if (a == "--p1") {
      ok = need_double(cfg.p1_Pa);
      p1_given = true;
    } else if (a == "--t-end") {
      ok = need_double(cfg.t_end_s);
    } else if (a == "--domain-m") {
      ok = need_double(cfg.domain_m);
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
  if (!p1_given) {
    // Section 9.1: p1 = rho1 a1^2/gamma with a1 = 1400 km/s.
    const double a1 = ref::kDefaultAmbientSoundSpeed_m_s;
    cfg.p1_Pa = cfg.rho1_kg_m3 * a1 * a1 / cfg.gamma;
  }
  if (!(cfg.t_end_s >= cfg.front_t2_s)) {
    std::fprintf(stderr, "error: --t-end must be >= %.17g s (front time)\n",
                 cfg.front_t2_s);
    return 1;
  }

  std::vector<ref::MetadataEntry> build = {
      {"source_sha256", AMHD_REFERENCE_SOURCE_DIGEST},
      {"source_git_head", AMHD_REFERENCE_GIT_REVISION},
      {"compiler", __VERSION__},
      {"long_double_digits",
       std::to_string(std::numeric_limits<long double>::digits)},
  };
  std::string cmd;
  for (int i = 0; i < argc; ++i) cmd += (i ? " " : "") + std::string(argv[i]);
  build.push_back({"command", cmd});

  ref::LagrangianPistonResult result;
  try {
    result = ref::RunLagrangianPiston(cfg);
  } catch (const ref::ReferenceError& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return e.kind() == ref::ErrorKind::kInvalidInput ? 1 : 2;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return 2;
  }

  try {
    const auto meta = ref::DescribeLagrangianPistonRun(cfg, result, build);
    ref::WriteLagrangianPistonFile(output, meta, result, overwrite);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return 2;
  }

  // ---- Summary and self-consistency verdict. ----
  const double tol = result.roundoff_tolerance;
  struct Item {
    const char* name;
    double value;
    double limit;
  };
  const Item items[] = {
      {"geometric_consistency_max_rel", result.geometric_consistency_max_rel, tol},
      {"mass_budget_rel", result.mass_budget_rel, tol},
      {"volume_budget_rel", result.volume_budget_rel, tol},
      {"momentum_budget_rel", result.momentum_budget_rel, tol},
      {"energy_budget_rel", result.energy_budget_rel, tol},
      {"wall_position_rel_error", result.wall_position_rel_error,
       kWallPositionRelTolerance},
  };
  bool consistent = true;
  std::printf("amhd-lagrangian-piston: cells=%zu steps=%lld wall_time_s=%.3f output=%s\n",
              result.cells, static_cast<long long>(result.steps),
              result.wall_time_s, output.c_str());
  for (const Item& it : items) {
    const bool ok = it.value <= it.limit;
    consistent = consistent && ok;
    std::printf("  %-32s %.3e (limit %.3e) %s\n", it.name, it.value, it.limit,
                ok ? "OK" : "EXCEEDED");
  }
  for (const ref::LagrangianFrontRecord* f : {&result.front1, &result.front2}) {
    if (f->ok)
      std::printf("  front at %6.1f s: %.9e m\n", f->time_s, f->position_m);
    else
      std::printf("  front at %6.1f s: NOT LOCATED (%s)\n", f->time_s,
                  f->error.c_str());
  }
  std::printf("  front speed: %.9e m/s  wall work: %.9e J/m2  wall x: %.9e m  "
              "far buffer: %.6e m (%lld cells)\n",
              result.front_speed_m_s, result.wall_work_J_m2,
              result.wall_position_exact_m, result.far_buffer_m,
              static_cast<long long>(result.far_buffer_cells));
  if (!result.front1.ok || !result.front2.ok || !consistent) return 3;
  return 0;
}
