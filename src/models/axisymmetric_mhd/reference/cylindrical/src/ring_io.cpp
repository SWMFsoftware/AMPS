// ring_io.cpp -- schema amhd-ring-reference-1 writer, strict reader and the
// pairwise comparison of result files.  See ring_io.hpp for the layout.

#include "amps_mhd_reference_cylindrical/ring_io.hpp"

#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>

namespace AMPS::MHD::Reference::Cylindrical {

namespace {

constexpr const char* kWriter = "Cylindrical::WriteRingFile";
constexpr const char* kReader = "Cylindrical::ReadRingFile";
constexpr const char* kComparer = "Cylindrical::CompareRingFiles";
constexpr int kLeadingColumns = 7;  // iR iz R_lo R_hi z_lo z_hi volume
constexpr int kTotalColumns = kLeadingColumns + kRingQuantities;

std::string D17(double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

std::string I64(long long v) { return std::to_string(v); }

std::string OneLine(std::string s) {
  for (char& c : s)
    if (c == '\n' || c == '\r' || c == '\t') c = ' ';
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

std::vector<std::string> RingFileColumns() {
  std::vector<std::string> cols = {"iR", "iz", "R_lo_m", "R_hi_m", "z_lo_m", "z_hi_m",
                                   "volume_m3"};
  for (const char* c : RingQuantityColumns()) cols.emplace_back(c);
  return cols;
}

std::string RingNormKey(int q) {
  if (q < 0 || q >= kRingQuantities)
    throw ReferenceError(ErrorKind::kInvalidInput, "Cylindrical::RingNormKey",
                         "no such quantity");
  // Column "int_<name>_<units>" -> key "norm_<name>_<units>".
  const std::string col = RingQuantityColumns()[static_cast<std::size_t>(q)];
  return "norm_" + col.substr(4);
}

std::vector<MetadataEntry> DescribeRingRun(
    const RingConfig& c, const RingResult& r,
    const std::vector<MetadataEntry>& build_identity) {
  std::vector<MetadataEntry> m;
  auto add = [&m](const std::string& k, const std::string& v) {
    m.push_back({k, OneLine(v)});
  };
  const double r0 = c.r0_m;
  const RingConfig fixture;  // Appendix B2 defaults
  const bool is_fixture =
      c.r0_m == fixture.r0_m && c.rho0_kg_m3 == fixture.rho0_kg_m3 &&
      c.alfven_speed_m_s == fixture.alfven_speed_m_s &&
      c.sound_speed_m_s == fixture.sound_speed_m_s && c.gamma == fixture.gamma &&
      c.mu0_H_m == fixture.mu0_H_m && c.amplitude == fixture.amplitude &&
      c.ring_r == fixture.ring_r && c.ring_z == fixture.ring_z && c.sigma == fixture.sigma &&
      c.t_end_factor == fixture.t_end_factor;
  add("schema", kRingSchema);
  add("generator", "amhd-cylindrical-ring");
  add("problem", is_fixture ? "magnetic-ring-1"
                            : "magnetic-ring-1 with modified physical parameters (diagnostic)");
  add("units", "SI");
  add("frame", "laboratory (inertial); cylindrical (R, phi, z), axisymmetric, z along the "
               "background field");
  add("equations", "ideal single-fluid MHD, gamma-law gas, no gravity, no heating");
  add("azimuthal_components", "omitted: v_phi = B_phi = 0 by symmetry, not stored");
  // ---- physics ----
  add("r0_m", D17(r0));
  add("rho0_kg_m3", D17(c.rho0_kg_m3));
  add("alfven_speed_m_s", D17(c.alfven_speed_m_s));
  add("sound_speed_m_s", D17(c.sound_speed_m_s));
  add("gamma", D17(c.gamma));
  add("mu0_H_m", D17(c.mu0_H_m));
  add("Bz0_T", D17(r.bz0_T));
  add("p0_Pa", D17(r.p0_Pa));
  add("E0_J_m3", D17(r.e0_J_m3));
  add("fast_speed_m_s", D17(r.fast_speed_m_s));
  add("amplitude", D17(c.amplitude));
  add("ring_R_m", D17(c.ring_r * r0));
  add("ring_z_m", D17(c.ring_z * r0));
  add("sigma_m", D17(c.sigma * r0));
  add("initial_perturbation",
      "p = p0 (1 + amplitude exp(-[(R - ring_R)^2 + (z - ring_z)^2]/(2 sigma^2))) at "
      "constant density, at rest, uniform B_z");
  add("t_end_factor", D17(c.t_end_factor));
  add("t_end_definition", "t_end_factor * r0 / sqrt(a^2 + vA^2)");
  add("t_end_s", D17(r.t_end_s));
  add("t_final_s", D17(r.t_final_s));
  // ---- mesh and time stepping ----
  add("r_min_m", D17(r.grid.r_min_m));
  add("r_max_m", D17(r.grid.r_max_m));
  add("z_min_m", D17(r.grid.z_min_m));
  add("z_max_m", D17(r.grid.z_max_m));
  add("cells_per_r0", I64(c.cells_per_r0));
  add("nr", I64(r.grid.nr));
  add("nz", I64(r.grid.nz));
  add("dr_m", D17(r.grid.dr_m()));
  add("dz_m", D17(r.grid.dz_m()));
  add("ghost_layers", I64(kGhostLayers));
  add("cfl_requested", D17(c.cfl));
  add("steps_requested", I64(c.steps));
  add("steps", I64(r.steps));
  add("dt_s", D17(r.dt_s));
  add("cfl_definition", "dt * alpha * (1/dr + 1/dz), alpha = max(|v| + sqrt(a^2 + vA^2))");
  add("cfl_initial", D17(r.cfl_initial));
  add("max_cfl_observed", D17(r.max_cfl_observed));
  // ---- method ----
  add("mesh", "uniform cylindrical (R, z) cells; cell edges coincide with bin edges");
  add("unknowns", "plain cell averages of R*(rho, rho v_R, rho v_z, E); nodal flux function "
                  "psi = R A_phi");
  add("reconstruction", "unlimited fifth-order upwind-biased, conserved variables, R-weighted "
                        "primitive function");
  add("flux", "global Lax-Friedrichs at face centres");
  add("face_quadrature", "fourth-order average/point conversion (transverse second difference)");
  add("source_quadrature", "P_t/R in R-momentum: fourth-order area mean of centre values");
  add("induction", "d psi/dt = -v.grad psi at nodes; sixth-order central derivative, "
                   "Lax-Friedrichs sixth-difference dissipation");
  add("divergence_control", "B is the discrete curl of psi: face fluxes divergence free by "
                            "construction");
  add("integrator", "classical four-stage fourth-order Runge-Kutta, fixed step");
  add("exterior", "unperturbed uniform state in " + I64(kGhostLayers) + " exterior layers");
  add("initial_quadrature_points", I64(c.gauss_points));
  // ---- comparison geometry ----
  add("window_r_lo_m", D17(c.window_r_lo * r0));
  add("window_r_hi_m", D17(c.window_r_hi * r0));
  add("window_z_lo_m", D17(c.window_z_lo * r0));
  add("window_z_hi_m", D17(c.window_z_hi * r0));
  add("bins_r", I64(c.bins_r));
  add("bins_z", I64(c.bins_z));
  add("cells_per_bin_r", I64(r.cells_per_bin_r));
  add("cells_per_bin_z", I64(r.cells_per_bin_z));
  add("bin_integrals",
      "volume integrals over the full ring bin (dV = 2 pi R dR dz) of the perturbation "
      "relative to the uniform state at t_final; exact sums of cell integrals");
  add("row_order", "iR outer, iz inner");
  // ---- flanks ----
  add("flank_z_lo_m", D17(c.flank_z_lo * r0));
  add("flank_z_hi_m", D17(c.flank_z_hi * r0));
  add("flank_definition",
      "time integral over [0, t_final] and area integral over the cylinder R = flank_R, "
      "flank_z_lo <= z <= flank_z_hi, 0 <= phi < 2 pi, of the flux along the normal pointing "
      "away from the ring; the stationary state has zero flux of energy, mass and z-momentum");
  add("flank_energy_flux", "(E + P_t) v_R - (v.B) B_R / mu0");
  add("flank_method", "6x6 Lagrange interpolation of centre point fluxes, composite "
                      "Gauss-Legendre along z, Runge-Kutta weights in time");
  add("flank_panels", I64(c.flank_panels));
  add("flank_gauss_points", I64(c.flank_gauss_points));
  const RingFlank* flanks[2] = {&r.flank_inner, &r.flank_outer};
  const char* tags[2] = {"flank_inner", "flank_outer"};
  for (int k = 0; k < 2; ++k) {
    const RingFlank& f = *flanks[k];
    const std::string t = tags[k];
    add(t + "_R_m", D17(f.r_m));
    add(t + "_normal", f.normal_sign < 0 ? "-R" : "+R");
    add(t + "_energy_J", D17(f.energy_J));
    add(t + "_mass_kg", D17(f.mass_kg));
    add(t + "_z_momentum_kg_m_s", D17(f.z_momentum_kg_m_s));
    add(t + "_face_aligned", f.face_aligned ? "1" : "0");
    if (f.face_aligned) {
      add(t + "_energy_face_J", D17(f.energy_face_J));
      add(t + "_mass_face_kg", D17(f.mass_face_kg));
      add(t + "_z_momentum_face_kg_m_s", D17(f.z_momentum_face_kg_m_s));
    }
  }
  // ---- norms ----
  add("norm_definition", "sum over the bins of |bin integral|");
  for (int q = 0; q < kRingQuantities; ++q)
    add(RingNormKey(q), D17(r.norm[static_cast<std::size_t>(q)]));
  // ---- self-consistency ----
  add("max_rel_divergence", D17(r.max_rel_divergence));
  add("divergence_tolerance", D17(r.divergence_tolerance));
  add("mass_budget_rel", D17(r.mass_budget_rel));
  add("z_momentum_budget_rel", D17(r.z_momentum_budget_rel));
  add("r_momentum_budget_rel", D17(r.r_momentum_budget_rel));
  add("energy_budget_rel", D17(r.energy_budget_rel));
  add("roundoff_tolerance", D17(r.roundoff_tolerance));
  add("boundary_max_rel_perturbation", D17(r.boundary_max_rel_perturbation));
  add("boundary_tolerance", D17(r.boundary_tolerance));
  add("initial_window_dp_J", D17(r.initial_window_dp_J));
  add("initial_window_dp_exact_J", D17(r.initial_window_dp_exact_J));
  add("initial_window_dp_rel_error", D17(r.initial_window_dp_rel_error));
  add("initial_bin_operator_tolerance", D17(r.initial_bin_operator_tolerance));
  add("z_mirror_asymmetry", D17(r.z_mirror_asymmetry));
  add("total_mass_initial_kg_per_rad", D17(r.totals_initial[kMass]));
  add("total_mass_final_kg_per_rad", D17(r.totals_final[kMass]));
  add("total_energy_initial_J_per_rad", D17(r.totals_initial[kEnergy]));
  add("total_energy_final_J_per_rad", D17(r.totals_final[kEnergy]));
  add("total_z_momentum_final_kg_m_s_per_rad", D17(r.totals_final[kMomentumZ]));
  add("boundary_receipt_mass_kg_per_rad", D17(r.receipts[kMass]));
  add("boundary_receipt_energy_J_per_rad", D17(r.receipts[kEnergy]));
  add("min_density_kg_m3", D17(r.min_density_kg_m3));
  add("min_pressure_Pa", D17(r.min_pressure_Pa));
  add("max_speed_m_s", D17(r.max_speed_m_s));
  std::string verdict = "OK";
  if (!r.failed_checks.empty()) {
    verdict = "FAILED:";
    for (const std::string& s : r.failed_checks) verdict += " " + s;
  }
  add("self_checks", verdict);
  for (const MetadataEntry& e : build_identity) add(e.key, e.value);
  add("wall_time_s", D17(r.wall_time_s));
  return m;
}

void WriteRingFile(const std::string& path, const std::vector<MetadataEntry>& metadata,
                   const RingResult& r, bool overwrite) {
  if (path.empty()) throw ReferenceError(ErrorKind::kIo, kWriter, "empty output path");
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
    if (e.key.empty() || e.key.find('=') != std::string::npos ||
        e.key.find('\n') != std::string::npos) {
      std::fclose(f);
      std::remove(tmp.c_str());
      throw ReferenceError(ErrorKind::kIo, kWriter, "invalid metadata key '" + e.key + "'");
    }
    ok = ok && std::fprintf(f, "# %s=%s\n", e.key.c_str(), e.value.c_str()) > 0;
  }
  const std::vector<std::string> cols = RingFileColumns();
  for (std::size_t k = 0; k < cols.size(); ++k)
    ok = ok && std::fprintf(f, "%s%s", cols[k].c_str(), k + 1 < cols.size() ? "\t" : "\n") > 0;
  for (const RingBin& b : r.bins) {
    if (!ok) break;
    ok = std::fprintf(f, "%d\t%d\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g", b.ir, b.iz, b.r_lo_m,
                      b.r_hi_m, b.z_lo_m, b.z_hi_m, b.volume_m3) > 0;
    for (int q = 0; q < kRingQuantities && ok; ++q)
      ok = std::fprintf(f, "\t%.17g", b.integral[static_cast<std::size_t>(q)]) > 0;
    ok = ok && std::fprintf(f, "\n") > 0;
  }
  if (std::fclose(f) != 0) ok = false;
  if (!ok) {
    std::remove(tmp.c_str());
    throw ReferenceError(ErrorKind::kIo, kWriter, "write error on '" + tmp + "' (disk full?)");
  }
  if (std::rename(tmp.c_str(), path.c_str()) != 0) {
    std::remove(tmp.c_str());
    throw ReferenceError(ErrorKind::kIo, kWriter,
                         "cannot rename '" + tmp + "' to '" + path + "'");
  }
}

bool RingFile::Has(const std::string& key) const {
  for (const MetadataEntry& e : metadata)
    if (e.key == key) return true;
  return false;
}

const std::string& RingFile::Get(const std::string& key) const {
  for (const MetadataEntry& e : metadata)
    if (e.key == key) return e.value;
  throw ReferenceError(ErrorKind::kIo, kReader, path + ": missing metadata key '" + key + "'");
}

double RingFile::GetDouble(const std::string& key) const {
  const std::string& v = Get(key);
  errno = 0;
  char* end = nullptr;
  const double d = std::strtod(v.c_str(), &end);
  if (end == v.c_str() || *end != '\0' || errno == ERANGE)
    throw ReferenceError(ErrorKind::kIo, kReader,
                         path + ": metadata key '" + key + "' value '" + v + "' is not a number");
  return d;
}

long long RingFile::GetInt(const std::string& key) const {
  const std::string& v = Get(key);
  errno = 0;
  char* end = nullptr;
  const long long n = std::strtoll(v.c_str(), &end, 10);
  if (end == v.c_str() || *end != '\0' || errno == ERANGE)
    throw ReferenceError(ErrorKind::kIo, kReader,
                         path + ": metadata key '" + key + "' value '" + v +
                             "' is not an integer");
  return n;
}

RingFile ReadRingFile(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw ReferenceError(ErrorKind::kIo, kReader, "cannot open '" + path + "'");
  RingFile out;
  out.path = path;
  std::string expected_header;
  {
    const std::vector<std::string> cols = RingFileColumns();
    for (std::size_t k = 0; k < cols.size(); ++k)
      expected_header += cols[k] + (k + 1 < cols.size() ? "\t" : "");
  }
  std::string line;
  std::size_t line_no = 0;
  bool header_seen = false;
  while (std::getline(in, line)) {
    ++line_no;
    auto fail = [&](const std::string& msg) -> void {
      throw ReferenceError(ErrorKind::kIo, kReader,
                           path + ":" + std::to_string(line_no) + ": " + msg);
    };
    if (!header_seen) {
      if (line.rfind("# ", 0) == 0) {
        const std::size_t eq = line.find('=');
        if (eq == std::string::npos) fail("metadata line without '='");
        out.metadata.push_back({line.substr(2, eq - 2), line.substr(eq + 1)});
        if (out.metadata.size() == 1 &&
            (out.metadata[0].key != "schema" || out.metadata[0].value != kRingSchema))
          fail("first metadata entry must be schema=" + std::string(kRingSchema));
        continue;
      }
      if (out.metadata.empty()) fail("missing schema metadata");
      if (line != expected_header) fail("unexpected column header");
      header_seen = true;
      continue;
    }
    double row[kTotalColumns];
    const char* p = line.c_str();
    for (int k = 0; k < kTotalColumns; ++k) {
      errno = 0;
      char* end = nullptr;
      row[k] = std::strtod(p, &end);
      if (end == p || errno == ERANGE || !std::isfinite(row[k]))
        fail("column " + std::to_string(k) + " is not a finite number");
      const char expect = (k + 1 < kTotalColumns) ? '\t' : '\0';
      if (*end != expect)
        fail("malformed row (expected " + std::to_string(kTotalColumns) +
             " tab-separated values)");
      p = end + (k + 1 < kTotalColumns ? 1 : 0);
    }
    if (row[0] != std::floor(row[0]) || row[1] != std::floor(row[1]) || row[0] < 0 || row[1] < 0)
      fail("bin indices must be non-negative integers");
    RingBin b;
    b.ir = static_cast<int>(row[0]);
    b.iz = static_cast<int>(row[1]);
    b.r_lo_m = row[2];
    b.r_hi_m = row[3];
    b.z_lo_m = row[4];
    b.z_hi_m = row[5];
    b.volume_m3 = row[6];
    for (int q = 0; q < kRingQuantities; ++q)
      b.integral[static_cast<std::size_t>(q)] = row[kLeadingColumns + q];
    out.bins.push_back(b);
  }
  if (!header_seen)
    throw ReferenceError(ErrorKind::kIo, kReader, path + ": no column header");
  const long long bins_r = out.GetInt("bins_r"), bins_z = out.GetInt("bins_z");
  if (bins_r < 1 || bins_z < 1 ||
      static_cast<long long>(out.bins.size()) != bins_r * bins_z)
    throw ReferenceError(ErrorKind::kIo, kReader,
                         path + ": expected " + std::to_string(bins_r * bins_z) +
                             " rows, found " + std::to_string(out.bins.size()));
  for (long long ir = 0; ir < bins_r; ++ir)
    for (long long iz = 0; iz < bins_z; ++iz) {
      const RingBin& b = out.bins[static_cast<std::size_t>(ir * bins_z + iz)];
      if (b.ir != ir || b.iz != iz)
        throw ReferenceError(ErrorKind::kIo, kReader,
                             path + ": rows are not ordered iR outer, iz inner");
    }
  return out;
}

const char* ToString(RingPairKind kind) {
  switch (kind) {
    case RingPairKind::kSameSetup: return "same-setup";
    case RingPairKind::kRefinement: return "refinement";
    case RingPairKind::kTemporal: return "temporal";
    case RingPairKind::kDomain: return "domain";
    case RingPairKind::kMixed: return "mixed";
  }
  return "unknown";
}

RingPairComparison CompareRingFiles(const RingFile& a, const RingFile& b) {
  // The physical problem and the comparison geometry must be identical:
  // these keys are compared as numbers (bitwise equal doubles).
  const char* same_keys[] = {
      "r0_m", "rho0_kg_m3", "alfven_speed_m_s", "sound_speed_m_s", "gamma", "mu0_H_m",
      "amplitude", "ring_R_m", "ring_z_m", "sigma_m", "t_end_s", "window_r_lo_m",
      "window_r_hi_m", "window_z_lo_m", "window_z_hi_m", "bins_r", "bins_z",
      "flank_z_lo_m", "flank_z_hi_m", "flank_inner_R_m", "flank_outer_R_m"};
  for (const char* key : same_keys) {
    if (a.GetDouble(key) != b.GetDouble(key))
      throw ReferenceError(ErrorKind::kInvalidInput, kComparer,
                           std::string("files differ in '") + key + "': " + a.Get(key) +
                               " vs " + b.Get(key) + " (" + a.path + ", " + b.path + ")");
  }
  if (a.bins.size() != b.bins.size())
    throw ReferenceError(ErrorKind::kInvalidInput, kComparer, "different number of bins");

  RingPairComparison out;
  const bool same_mesh = a.GetInt("cells_per_r0") == b.GetInt("cells_per_r0");
  const bool same_steps = a.GetInt("steps") == b.GetInt("steps");
  const bool same_domain =
      a.GetDouble("r_min_m") == b.GetDouble("r_min_m") &&
      a.GetDouble("r_max_m") == b.GetDouble("r_max_m") &&
      a.GetDouble("z_min_m") == b.GetDouble("z_min_m") &&
      a.GetDouble("z_max_m") == b.GetDouble("z_max_m");
  if (same_mesh && same_steps && same_domain)
    out.kind = RingPairKind::kSameSetup;
  else if (!same_mesh && same_domain)
    out.kind = RingPairKind::kRefinement;  // the step count follows the mesh
  else if (same_mesh && same_domain)
    out.kind = RingPairKind::kTemporal;
  else if (same_mesh && same_steps)
    out.kind = RingPairKind::kDomain;
  else
    out.kind = RingPairKind::kMixed;

  // Bin edges must agree to rounding (they are computed from different mesh
  // origins): 1e-12 of the edge value.
  const double edge_tol = 1.0e-12;
  for (std::size_t k = 0; k < a.bins.size(); ++k) {
    const RingBin& x = a.bins[k];
    const RingBin& y = b.bins[k];
    const double scale = std::fabs(y.r_hi_m) + std::fabs(y.z_hi_m) + std::fabs(y.z_lo_m);
    if (std::fabs(x.r_lo_m - y.r_lo_m) > edge_tol * scale ||
        std::fabs(x.r_hi_m - y.r_hi_m) > edge_tol * scale ||
        std::fabs(x.z_lo_m - y.z_lo_m) > edge_tol * scale ||
        std::fabs(x.z_hi_m - y.z_hi_m) > edge_tol * scale)
      throw ReferenceError(ErrorKind::kInvalidInput, kComparer,
                           "bin " + std::to_string(k) + " has different edges in the two files");
  }
  for (int q = 0; q < kRingQuantities; ++q) {
    const std::size_t qq = static_cast<std::size_t>(q);
    CompensatedSum norm, diff;
    for (std::size_t k = 0; k < a.bins.size(); ++k) {
      norm.Add(std::fabs(b.bins[k].integral[qq]));
      diff.Add(std::fabs(a.bins[k].integral[qq] - b.bins[k].integral[qq]));
    }
    out.norm[qq] = norm.value();
    out.abs_difference[qq] = diff.value();
    out.rel_difference[qq] = norm.value() > 0.0
                                 ? diff.value() / norm.value()
                                 : (diff.value() > 0.0 ? std::numeric_limits<double>::infinity()
                                                       : 0.0);
    if (out.rel_difference[qq] > out.max_rel_difference)
      out.max_rel_difference = out.rel_difference[qq];
  }
  const char* flank_keys[2] = {"flank_inner_energy_J", "flank_outer_energy_J"};
  for (std::size_t k = 0; k < 2; ++k) {
    out.flank_energy_a[k] = a.GetDouble(flank_keys[k]);
    out.flank_energy_b[k] = b.GetDouble(flank_keys[k]);
    out.flank_energy_rel[k] =
        out.flank_energy_b[k] != 0.0
            ? std::fabs(out.flank_energy_a[k] - out.flank_energy_b[k]) /
                  std::fabs(out.flank_energy_b[k])
            : (out.flank_energy_a[k] != 0.0 ? std::numeric_limits<double>::infinity() : 0.0);
  }
  return out;
}

}  // namespace AMPS::MHD::Reference::Cylindrical
