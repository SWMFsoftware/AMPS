// lagrangian_piston_io.cpp -- schema amhd-lagrangian-reference-1 writer and
// strict reader for the Lagrangian piston reference.
//
// File layout (plain text, UTF-8/ASCII):
//   # key=value                       metadata, one per line, first key "schema"
//   x_left_m<TAB>x_right_m<TAB>...    exact column header (8 columns)
//   <17 significant digits>...        one row per Lagrangian cell, piston outward
// Doubles are printed with %.17g, which round-trips IEEE binary64 exactly.

#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>

#include "amps_mhd_reference/gas_riemann.hpp"
#include "amps_mhd_reference/lagrangian_piston.hpp"

namespace AMPS::MHD::Reference {
namespace {

constexpr const char* kWriter = "WriteLagrangianPistonFile";
constexpr const char* kReader = "ReadLagrangianPistonFile";

std::string D17(double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

std::string I64(std::int64_t v) { return std::to_string(v); }

// Metadata values must be single-line and must not contain '=' ambiguity in
// the key; error texts are sanitised (newlines and tabs -> spaces).
std::string OneLine(std::string s) {
  for (char& c : s)
    if (c == '\n' || c == '\r' || c == '\t') c = ' ';
  return s;
}

// "135" for whole seconds, otherwise e.g. "137p5" (no '.' inside keys).
std::string TimeTag(double t) {
  if (t == std::floor(t) && std::fabs(t) < 1e15) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%.0f", t);
    return buf;
  }
  std::string s = D17(t);
  for (char& c : s)
    if (c == '.') c = 'p';
  return s;
}

bool FileExists(const std::string& path) {
  std::FILE* f = std::fopen(path.c_str(), "r");
  if (f) {
    std::fclose(f);
    return true;
  }
  return false;
}

}  // namespace

const std::array<const char*, 8>& LagrangianPistonColumns() {
  static const std::array<const char*, 8> kColumns = {
      "x_left_m", "x_right_m",  "mass_kg_m2", "momentum_kg_m_s_m2",
      "energy_J_m2", "rho_kg_m3", "v_m_s",     "p_Pa"};
  return kColumns;
}

std::vector<MetadataEntry> DescribeLagrangianPistonRun(
    const LagrangianPistonConfig& c, const LagrangianPistonResult& r,
    const std::vector<MetadataEntry>& build_identity) {
  std::vector<MetadataEntry> m;
  auto add = [&m](const std::string& k, const std::string& v) {
    m.push_back({k, OneLine(v)});
  };
  add("schema", kLagrangianPistonSchema);
  add("generator", "amhd-lagrangian-piston");
  add("frame", "laboratory; piston starts at x=0 and moves towards +x");
  add("units", "SI");
  // Inputs.
  add("U_m_s", D17(c.piston_speed_m_s));
  add("gamma", D17(c.gamma));
  add("rho1_kg_m3", D17(c.rho1_kg_m3));
  add("p1_Pa", D17(c.p1_Pa));
  add("a1_m_s", D17(std::sqrt(c.gamma * c.p1_Pa / c.rho1_kg_m3)));
  add("start", c.ramp_s == 0.0 ? "sudden" : "ramp_sin2");
  add("ramp_s", D17(c.ramp_s));
  add("t_end_s", D17(c.t_end_s));
  add("front_t1_s", D17(c.front_t1_s));
  add("front_t2_s", D17(c.front_t2_s));
  add("domain_m", D17(c.domain_m));
  add("intervals_per_2e9", I64(c.intervals_per_2e9));
  add("cells", I64(static_cast<std::int64_t>(r.cells)));
  add("dm_kg_m2", D17(r.dm_kg_m2));
  add("cfl", D17(c.cfl));
  add("dt_factor", D17(c.dt_factor));
  add("effective_cfl", D17(c.cfl * c.dt_factor));
  // Method identity.
  add("equations", "1-D Euler, Lagrangian mass coordinate, ideal gamma-law gas");
  add("reconstruction",
      "piecewise-linear (tau,v,p) in mass, characteristic-variable limiting");
  add("limiter", "van Leer harmonic");
  add("integrator", "SSP-RK3 (Shu-Osher), increment form");
  add("riemann", "exact, safeguarded Newton on star pressure");
  add("riemann_rel_step_tolerance", D17(kRiemannRelStepTolerance));
  add("wall_flux", "exact one-sided Riemann problem, contact velocity w(t)");
  add("far_boundary", "exact stationary upstream state (causal buffer)");
  add("front_rule", "Section 9.3 item 3 leading half-density jump (LocateLeadingFront)");
  add("front_detection_excess_fraction", D17(c.front_options.detection_excess_fraction));
  add("front_plateau_fraction", D17(c.front_options.plateau_fraction));
  add("front_post_shock_gap_cells", I64(static_cast<std::int64_t>(c.front_options.post_shock_gap_cells)));
  add("front_post_shock_window_cells", I64(static_cast<std::int64_t>(c.front_options.post_shock_window_cells)));
  add("front_ambiguity_fraction", D17(c.front_options.ambiguity_fraction));
  add("front_window_linearity_fraction", D17(c.front_options.window_linearity_fraction));
  add("front_min_upstream_cells", I64(static_cast<std::int64_t>(c.front_options.min_upstream_cells)));
  // Results.
  add("steps", I64(r.steps));
  add("t_final_s", D17(r.t_final_s));
  add("min_dt_s", D17(r.min_dt_s));
  add("max_dt_s", D17(r.max_dt_s));
  add("wall_position_m", D17(r.wall_position_exact_m));
  add("wall_position_integrated_m", D17(r.wall_position_integrated_m));
  add("wall_position_rel_error", D17(r.wall_position_rel_error));
  add("wall_work_J_m2", D17(r.wall_work_J_m2));
  add("wall_impulse_Pa_s", D17(r.wall_impulse_Pa_s));
  add("wall_pressure_last_step_Pa", D17(r.wall_pressure_final_Pa));
  add("far_impulse_Pa_s", D17(r.far_impulse_Pa_s));
  add("far_work_J_m2", D17(r.far_work_J_m2));
  const std::string t1 = TimeTag(r.front1.time_s), t2 = TimeTag(r.front2.time_s);
  for (const LagrangianFrontRecord* f : {&r.front1, &r.front2}) {
    const std::string tag = "front_" + TimeTag(f->time_s);
    add(tag + "_status", f->ok ? "OK" : "ERROR " + f->error);
    add(tag + "_m", D17(f->position_m));
    if (f->ok) {
      add(tag + "_rho_post_kg_m3", D17(f->detail.rho_post_kg_m3));
      add(tag + "_rho_half_kg_m3", D17(f->detail.rho_half_kg_m3));
      add(tag + "_transition_faces",
          I64(static_cast<std::int64_t>(f->detail.transition_faces)));
      add(tag + "_window_max_deviation_fraction",
          D17(f->detail.window_max_deviation_fraction));
      add(tag + "_distance_from_wall_m",
          D17(f->position_m - PistonDisplacement_m(c, f->time_s)));
    }
  }
  add("front_speed_" + t1 + "_" + t2 + "_m_s", D17(r.front_speed_m_s));
  add("front_cell", I64(r.front_cell));
  add("far_buffer_m", D17(r.far_buffer_m));
  add("far_buffer_cells", I64(r.far_buffer_cells));
  add("min_far_buffer_cells", I64(r.min_far_buffer_cells));
  add("geometric_consistency_max_rel", D17(r.geometric_consistency_max_rel));
  add("mass_budget_rel", D17(r.mass_budget_rel));
  add("volume_budget_rel", D17(r.volume_budget_rel));
  add("momentum_budget_rel", D17(r.momentum_budget_rel));
  add("energy_budget_rel", D17(r.energy_budget_rel));
  add("roundoff_tolerance", D17(r.roundoff_tolerance));
  add("total_mass_kg_m2", D17(r.total_mass_kg_m2));
  add("initial_energy_J_m2", D17(r.initial_energy_J_m2));
  add("final_energy_J_m2", D17(r.final_energy_J_m2));
  add("final_momentum_kg_m_s_m2", D17(r.final_momentum_kg_m_s_m2));
  add("riemann_solves", I64(r.riemann_solves));
  add("riemann_trivial", I64(r.riemann_trivial));
  add("riemann_newton_iterations", I64(r.riemann_newton_iterations));
  add("riemann_max_iterations", I64(r.riemann_max_iterations));
  if (c.ramp_s == 0.0) {
    // Convenience copy of the exact sudden-start solution (Section 9.2).
    const SuddenPistonSolution ex =
        SuddenPistonShock(c.gamma, c.rho1_kg_m3, c.p1_Pa, c.piston_speed_m_s);
    add("exact_mach", D17(ex.mach));
    add("exact_shock_speed_m_s", D17(ex.shock_speed_m_s));
    add("exact_rho2_kg_m3", D17(ex.rho2_kg_m3));
    add("exact_p2_Pa", D17(ex.p2_Pa));
    add("exact_wall_work_J_m2", D17(ex.WallWork_J_m2(r.t_final_s)));
    add("exact_separation_m", D17(ex.Separation_m(r.t_final_s)));
    add("front_speed_rel_error",
        D17(std::fabs(r.front_speed_m_s - ex.shock_speed_m_s) / ex.shock_speed_m_s));
    add("wall_work_rel_error",
        D17(std::fabs(r.wall_work_J_m2 - ex.WallWork_J_m2(r.t_final_s)) /
            ex.WallWork_J_m2(r.t_final_s)));
  }
  for (const MetadataEntry& e : build_identity) add(e.key, e.value);
  add("wall_time_s", D17(r.wall_time_s));
  return m;
}

void WriteLagrangianPistonFile(const std::string& path,
                               const std::vector<MetadataEntry>& metadata,
                               const LagrangianPistonResult& r,
                               bool overwrite) {
  if (path.empty())
    throw ReferenceError(ErrorKind::kIo, kWriter, "empty output path");
  if (!overwrite && FileExists(path))
    throw ReferenceError(ErrorKind::kIo, kWriter,
                         "refusing to overwrite existing result '" + path +
                             "' (pass --overwrite to replace it explicitly)");
  const std::string tmp = path + ".partial";
  std::FILE* f = std::fopen(tmp.c_str(), "w");
  if (!f)
    throw ReferenceError(ErrorKind::kIo, kWriter,
                         "cannot open '" + tmp + "' for writing: " +
                             std::string(std::strerror(errno)));
  bool ok = true;
  for (const MetadataEntry& e : metadata) {
    if (e.key.find('=') != std::string::npos ||
        e.key.find('\n') != std::string::npos) {
      std::fclose(f);
      std::remove(tmp.c_str());
      throw ReferenceError(ErrorKind::kIo, kWriter,
                           "invalid metadata key '" + e.key + "'");
    }
    ok = ok && std::fprintf(f, "# %s=%s\n", e.key.c_str(), e.value.c_str()) > 0;
  }
  const auto& cols = LagrangianPistonColumns();
  for (std::size_t k = 0; k < cols.size(); ++k)
    ok = ok && std::fprintf(f, "%s%s", cols[k], k + 1 < cols.size() ? "\t" : "\n") > 0;
  for (std::size_t j = 0; j < r.cells && ok; ++j) {
    ok = std::fprintf(f, "%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n",
                      r.x_left_m[j], r.x_right_m[j], r.mass_kg_m2[j],
                      r.momentum_kg_m_s_m2[j], r.energy_J_m2[j], r.rho_kg_m3[j],
                      r.v_m_s[j], r.p_Pa[j]) > 0;
  }
  if (std::fclose(f) != 0) ok = false;
  if (!ok) {
    std::remove(tmp.c_str());
    throw ReferenceError(ErrorKind::kIo, kWriter,
                         "write error on '" + tmp + "' (disk full?)");
  }
  if (std::rename(tmp.c_str(), path.c_str()) != 0)
    throw ReferenceError(ErrorKind::kIo, kWriter,
                         "cannot rename '" + tmp + "' to '" + path + "'");
}

const std::string& LagrangianPistonFile::Get(const std::string& key) const {
  for (const MetadataEntry& e : metadata)
    if (e.key == key) return e.value;
  throw ReferenceError(ErrorKind::kIo, kReader, "missing metadata key '" + key + "'");
}

bool LagrangianPistonFile::Has(const std::string& key) const {
  for (const MetadataEntry& e : metadata)
    if (e.key == key) return true;
  return false;
}

double LagrangianPistonFile::GetDouble(const std::string& key) const {
  const std::string& v = Get(key);
  errno = 0;
  char* end = nullptr;
  const double d = std::strtod(v.c_str(), &end);
  if (end == v.c_str() || *end != '\0' || errno == ERANGE)
    throw ReferenceError(ErrorKind::kIo, kReader,
                         "metadata key '" + key + "' value '" + v +
                             "' is not a number");
  return d;
}

LagrangianPistonFile ReadLagrangianPistonFile(const std::string& path) {
  std::ifstream in(path);
  if (!in)
    throw ReferenceError(ErrorKind::kIo, kReader, "cannot open '" + path + "'");
  LagrangianPistonFile out;
  std::string line;
  std::size_t line_no = 0;
  bool header_seen = false;
  const auto& cols = LagrangianPistonColumns();
  std::string expected_header;
  for (std::size_t k = 0; k < cols.size(); ++k)
    expected_header += std::string(cols[k]) + (k + 1 < cols.size() ? "\t" : "");
  while (std::getline(in, line)) {
    ++line_no;
    auto fail = [&](const std::string& m) -> void {
      throw ReferenceError(ErrorKind::kIo, kReader,
                           path + ":" + std::to_string(line_no) + ": " + m);
    };
    if (!header_seen) {
      if (line.rfind("# ", 0) == 0) {
        const std::size_t eq = line.find('=');
        if (eq == std::string::npos) fail("metadata line without '='");
        out.metadata.push_back({line.substr(2, eq - 2), line.substr(eq + 1)});
        if (out.metadata.size() == 1 &&
            (out.metadata[0].key != "schema" ||
             out.metadata[0].value != kLagrangianPistonSchema))
          fail("first metadata entry must be schema=" +
               std::string(kLagrangianPistonSchema));
        continue;
      }
      if (out.metadata.empty()) fail("missing schema metadata");
      if (line != expected_header) fail("unexpected column header");
      header_seen = true;
      continue;
    }
    std::array<double, 8> row{};
    const char* p = line.c_str();
    for (std::size_t k = 0; k < 8; ++k) {
      errno = 0;
      char* end = nullptr;
      row[k] = std::strtod(p, &end);
      if (end == p || errno == ERANGE || !std::isfinite(row[k]))
        fail("column " + std::to_string(k) + " is not a finite number");
      const char expect = (k + 1 < 8) ? '\t' : '\0';
      if (*end != expect) fail("malformed row (expected 8 tab-separated values)");
      p = end + (k + 1 < 8 ? 1 : 0);
    }
    out.rows.push_back(row);
  }
  if (!header_seen)
    throw ReferenceError(ErrorKind::kIo, kReader, path + ": no column header");
  return out;
}

}  // namespace AMPS::MHD::Reference
