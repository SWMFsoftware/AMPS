// src/meridian_restart.cpp -- bytes of a durable restart (see
// amps_mhd/meridian_restart.hpp for the layout and the failure behaviour).
#include "amps_mhd/meridian_restart.hpp"

#include <array>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>

#include "amps_mhd/sha256.hpp"

namespace AMPS::MHD {
namespace {

// Two layouts are written and read (header).  "AMHDRST3": a run without the
// shock-front switch.  "AMHDRST4": the same fields followed by the block of
// the switch.
const char kMagic[8] = {'A', 'M', 'H', 'D', 'R', 'S', 'T', '3'};
const char kMagicSwitch[8] = {'A', 'M', 'H', 'D', 'R', 'S', 'T', '4'};

// Whether a record needs the block of the shock-front switch: any of its
// four fields differs from the value of a run without the switch.  The
// threshold is compared by its bits, so that a negative zero or a NaN is
// carried and not dropped.
bool NeedsSwitchBlock(const MeridianRestart& r) {
  std::uint64_t threshold_bits;
  std::memcpy(&threshold_bits, &r.shock_switch_threshold, 8);
  return r.shock_switch != 0 || threshold_bits != 0 || r.counters.shock_cells != 0 || r.counters.shock_faces != 0;
}
const std::uint8_t kOrder[4] = {0x01, 0x02, 0x03, 0x04};
// No array of a restart is longer than this many numbers (a plausibility
// bound against a corrupted length that would otherwise ask for memory).
constexpr std::uint64_t kMaxCount = std::uint64_t{1} << 32;

Error Bad(const std::string& detail) { return MakeError(Code::corrupt, "DecodeRestart", detail); }

// ---- encoder ---------------------------------------------------------------
struct Out {
  std::vector<std::uint8_t> b;
  void raw(const void* p, std::size_t n) {
    const std::uint8_t* q = static_cast<const std::uint8_t*>(p);
    b.insert(b.end(), q, q + n);
  }
  void u64(std::uint64_t v) {
    std::uint8_t w[8];
    for (int k = 0; k < 8; ++k) w[k] = static_cast<std::uint8_t>(v >> (8 * k));
    raw(w, 8);
  }
  void i32(int v) { u64(static_cast<std::uint64_t>(static_cast<std::int64_t>(v))); }
  void i64(std::int64_t v) { u64(static_cast<std::uint64_t>(v)); }
  void sum(const std::array<double, 3>& v) {
    for (int m = 0; m < 3; ++m) f64(v[m]);
  }
  void flag(bool v) { u64(v ? 1 : 0); }
  void f64(double v) {
    std::uint64_t w;
    std::memcpy(&w, &v, 8);
    u64(w);
  }
  void str(const std::string& s) {
    u64(s.size());
    raw(s.data(), s.size());
  }
  void vec(const std::vector<double>& v) {
    u64(v.size());
    for (double x : v) f64(x);
  }
};

// ---- decoder ---------------------------------------------------------------
struct In {
  const std::vector<std::uint8_t>& b;
  std::size_t at = 0, end = 0;
  bool ok = true;
  bool need(std::size_t n) {
    if (!ok || n > end - at) ok = false;
    return ok;
  }
  std::uint64_t u64() {
    if (!need(8)) return 0;
    std::uint64_t v = 0;
    for (int k = 0; k < 8; ++k) v |= static_cast<std::uint64_t>(b[at + k]) << (8 * k);
    at += 8;
    return v;
  }
  int i32() {
    const std::int64_t v = static_cast<std::int64_t>(u64());
    if (v < std::numeric_limits<int>::min() || v > std::numeric_limits<int>::max()) ok = false;
    return ok ? static_cast<int>(v) : 0;
  }
  std::int64_t i64() { return static_cast<std::int64_t>(u64()); }
  bool flag() {
    const std::uint64_t v = u64();
    if (v > 1) ok = false;
    return v == 1;
  }
  std::array<double, 3> sum() {
    std::array<double, 3> v{};
    for (int m = 0; m < 3; ++m) v[m] = f64();
    return v;
  }
  double f64() {
    const std::uint64_t w = u64();
    double v;
    std::memcpy(&v, &w, 8);
    return v;
  }
  std::string str() {
    const std::uint64_t n = u64();
    if (n > kMaxCount || !need(static_cast<std::size_t>(n))) {
      ok = false;
      return std::string();
    }
    std::string s(reinterpret_cast<const char*>(b.data() + at), static_cast<std::size_t>(n));
    at += static_cast<std::size_t>(n);
    return s;
  }
  std::vector<double> vec() {
    const std::uint64_t n = u64();
    if (n > kMaxCount || !need(static_cast<std::size_t>(n) * 8)) {
      ok = false;
      return {};
    }
    std::vector<double> v(static_cast<std::size_t>(n));
    for (double& x : v) x = f64();
    return v;
  }
};

}  // namespace

std::vector<std::uint8_t> EncodeRestart(const MeridianRestart& r) {
  Out o;
  // A record without the switch keeps the layout "AMHDRST3", byte for byte as
  // before the switch existed.
  const bool with_switch = NeedsSwitchBlock(r);
  o.raw(with_switch ? kMagicSwitch : kMagic, 8);
  o.raw(kOrder, 4);
  // identity
  o.flag(r.spherical);
  o.vec(r.r_face_m);
  o.vec(r.theta_face_rad);
  o.str(r.problem);
  o.str(r.face_solver);
  o.f64(r.gamma);
  o.f64(r.mu0);
  o.i32(r.order);
  o.i32(r.max_halvings);
  o.i32(r.tags);
  o.f64(r.cfl);
  o.i32(r.inner);
  o.i32(r.outer);
  o.i32(r.lower);
  o.i32(r.upper);
  o.flag(r.subtract_equilibrium);
  o.flag(r.freeze_fluid);
  o.i32(r.fault);
  o.f64(r.start_s);
  // stage B identity
  o.f64(r.gm_m3_s2);
  o.i32(r.energy_convention);
  o.flag(r.heating);
  o.i32(r.transport);
  o.i32(r.quadrature_points);
  o.i32(r.sector_cells);
  o.flag(r.audit_boundary);
  o.i64(r.force_two_wave_radial_face);
  o.flag(r.polar_source_at_face_centroid);
  o.str(r.quiet);
  o.vec(r.potential_cell_J_kg);
  for (int q = 0; q < kMeridianLedgerQuantities; ++q) o.f64(r.quiet_total[q]);
  // accepted state
  const MeridianSolution& u = r.solution;
  o.vec(u.mass);
  o.vec(u.pr);
  o.vec(u.ptheta);
  o.vec(u.lz);
  o.vec(u.etot);
  for (int q = 0; q < kMeridianMaxTags; ++q) o.vec(u.tag_mass[q]);
  o.vec(u.fluxes.flux_r);
  o.vec(u.fluxes.flux_theta);
  o.vec(u.fluxes.flux_phi);
  o.f64(u.time_s);
  o.u64(u.generation);
  // ledger
  for (int q = 0; q < kMeridianLedgerQuantities; ++q) {
    for (int m = 0; m < 3; ++m) o.f64(r.boundary[q][m]);
    for (int m = 0; m < 3; ++m) o.f64(r.source[q][m]);
    for (int m = 0; m < 3; ++m) o.f64(r.equilibrium[q][m]);
    o.f64(r.initial_total[q]);
  }
  // raw ledger, fixed sector, per-side totals, heating, boundary audit
  for (int q = 0; q < kMeridianLedgerQuantities; ++q) {
    o.sum(r.raw_boundary[q]);
    o.sum(r.raw_source[q]);
    o.sum(r.correction[q]);
    o.sum(r.sector_boundary[q]);
    o.sum(r.sector_source[q]);
    o.f64(r.sector_initial_total[q]);
    for (int side = 0; side < 4; ++side) {
      o.sum(r.side_effective[side][q]);
      o.sum(r.side_raw[side][q]);
    }
    o.sum(r.audit_mismatch[q]);
    o.sum(r.audit_expected[q]);
    o.sum(r.audit_aggregate[q]);
    o.sum(r.audit_operand[q]);
  }
  o.sum(r.heating_acc);
  o.u64(r.audit_entries);
  o.f64(r.audit_worst);
  o.u64(r.audit_worst_generation);
  for (int m = 0; m < 4; ++m) o.i32(r.audit_worst_where[m]);
  // scale of the constrained-transport drift, per edge
  o.vec(r.edge_abs_Wb);
  // counters and rejection history
  const MeridianCounters& c = r.counters;
  o.u64(c.steps);
  o.u64(c.halvings);
  o.str(c.last_rejection);
  o.u64(c.face_solves);
  o.u64(c.face_fallbacks);
  o.u64(c.degenerate_limits);
  o.u64(c.compatible_hll_edges);
  o.u64(c.slope_reductions);
  o.f64(c.min_rho);
  o.f64(c.min_p);
  o.f64(c.min_internal_fraction);
  o.f64(c.max_flux_imbalance);
  o.f64(c.max_flux_drift);
  o.f64(c.last_dt_s);
  // block of the shock-front switch ("AMHDRST4" only): identity, then counters
  if (with_switch) {
    o.i32(r.shock_switch);
    o.f64(r.shock_switch_threshold);
    o.u64(c.shock_cells);
    o.u64(c.shock_faces);
  }
  // digest of everything above
  Sha256 h;
  h.Update(o.b.data(), o.b.size());
  const Sha256::Digest d = h.Finish();
  o.raw(d.data(), d.size());
  return o.b;
}

Result<MeridianRestart> DecodeRestart(const std::vector<std::uint8_t>& bytes) {
  const std::size_t kHead = 12, kTail = Sha256::kDigestBytes;
  if (bytes.size() < kHead + kTail) return Bad("the record is shorter than its frame");
  const bool with_switch = std::memcmp(bytes.data(), kMagicSwitch, 8) == 0;
  if (!with_switch && std::memcmp(bytes.data(), kMagic, 8) != 0) return Bad("wrong magic: not a restart record of this format");
  if (std::memcmp(bytes.data() + 8, kOrder, 4) != 0) return Bad("unknown byte-order mark");
  // Integrity first: nothing of a damaged record is interpreted.
  Sha256 h;
  h.Update(bytes.data(), bytes.size() - kTail);
  const Sha256::Digest d = h.Finish();
  if (std::memcmp(d.data(), bytes.data() + bytes.size() - kTail, kTail) != 0)
    return Bad("the digest does not match the content");
  In in{bytes, kHead, bytes.size() - kTail};
  MeridianRestart r;
  r.spherical = in.flag();
  r.r_face_m = in.vec();
  r.theta_face_rad = in.vec();
  r.problem = in.str();
  r.face_solver = in.str();
  r.gamma = in.f64();
  r.mu0 = in.f64();
  r.order = in.i32();
  r.max_halvings = in.i32();
  r.tags = in.i32();
  r.cfl = in.f64();
  r.inner = in.i32();
  r.outer = in.i32();
  r.lower = in.i32();
  r.upper = in.i32();
  r.subtract_equilibrium = in.flag();
  r.freeze_fluid = in.flag();
  r.fault = in.i32();
  r.start_s = in.f64();
  r.gm_m3_s2 = in.f64();
  r.energy_convention = in.i32();
  r.heating = in.flag();
  r.transport = in.i32();
  r.quadrature_points = in.i32();
  r.sector_cells = in.i32();
  r.audit_boundary = in.flag();
  r.force_two_wave_radial_face = in.i64();
  r.polar_source_at_face_centroid = in.flag();
  r.quiet = in.str();
  r.potential_cell_J_kg = in.vec();
  for (int q = 0; q < kMeridianLedgerQuantities; ++q) r.quiet_total[q] = in.f64();
  MeridianSolution& u = r.solution;
  u.mass = in.vec();
  u.pr = in.vec();
  u.ptheta = in.vec();
  u.lz = in.vec();
  u.etot = in.vec();
  for (int q = 0; q < kMeridianMaxTags; ++q) u.tag_mass[q] = in.vec();
  u.fluxes.flux_r = in.vec();
  u.fluxes.flux_theta = in.vec();
  u.fluxes.flux_phi = in.vec();
  u.time_s = in.f64();
  u.generation = in.u64();
  for (int q = 0; q < kMeridianLedgerQuantities; ++q) {
    for (int m = 0; m < 3; ++m) r.boundary[q][m] = in.f64();
    for (int m = 0; m < 3; ++m) r.source[q][m] = in.f64();
    for (int m = 0; m < 3; ++m) r.equilibrium[q][m] = in.f64();
    r.initial_total[q] = in.f64();
  }
  for (int q = 0; q < kMeridianLedgerQuantities; ++q) {
    r.raw_boundary[q] = in.sum();
    r.raw_source[q] = in.sum();
    r.correction[q] = in.sum();
    r.sector_boundary[q] = in.sum();
    r.sector_source[q] = in.sum();
    r.sector_initial_total[q] = in.f64();
    for (int side = 0; side < 4; ++side) {
      r.side_effective[side][q] = in.sum();
      r.side_raw[side][q] = in.sum();
    }
    r.audit_mismatch[q] = in.sum();
    r.audit_expected[q] = in.sum();
    r.audit_aggregate[q] = in.sum();
    r.audit_operand[q] = in.sum();
  }
  r.heating_acc = in.sum();
  r.audit_entries = in.u64();
  r.audit_worst = in.f64();
  r.audit_worst_generation = in.u64();
  for (int m = 0; m < 4; ++m) r.audit_worst_where[m] = in.i32();
  r.edge_abs_Wb = in.vec();
  MeridianCounters& c = r.counters;
  c.steps = in.u64();
  c.halvings = in.u64();
  c.last_rejection = in.str();
  c.face_solves = in.u64();
  c.face_fallbacks = in.u64();
  c.degenerate_limits = in.u64();
  c.compatible_hll_edges = in.u64();
  c.slope_reductions = in.u64();
  c.min_rho = in.f64();
  c.min_p = in.f64();
  c.min_internal_fraction = in.f64();
  c.max_flux_imbalance = in.f64();
  c.max_flux_drift = in.f64();
  c.last_dt_s = in.f64();
  if (with_switch) {
    r.shock_switch = in.i32();
    r.shock_switch_threshold = in.f64();
    c.shock_cells = in.u64();
    c.shock_faces = in.u64();
  }
  if (!in.ok) return Bad("the record ends inside a field or a length is implausible");
  if (in.at != in.end) return Bad("unread bytes follow the last field");
  // One encoding per record: a record without the switch is written in the
  // layout "AMHDRST3" and never as "AMHDRST4" with an empty block.
  if (with_switch && !NeedsSwitchBlock(r))
    return Bad("the layout AMHDRST4 holds no shock-front switch; such a record is written as AMHDRST3");
  return r;
}

std::string RestartDigestHex(const std::vector<std::uint8_t>& bytes) {
  const std::size_t kTail = Sha256::kDigestBytes;
  if (bytes.size() < kTail) return std::string();
  return Sha256Hex(bytes.data(), bytes.size() - kTail);
}

Status WriteRestartFile(const std::string& path, const MeridianRestart& record) {
  const std::vector<std::uint8_t> bytes = EncodeRestart(record);
  const std::string tmp = path + ".partial";
  {
    std::ofstream f(tmp, std::ios::binary | std::ios::trunc);
    if (!f) return MakeError(Code::io_failure, "WriteRestartFile", "cannot create " + tmp);
    f.write(reinterpret_cast<const char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
    f.flush();
    if (!f) {
      std::remove(tmp.c_str());
      return MakeError(Code::io_failure, "WriteRestartFile", "short write to " + tmp);
    }
  }
  if (std::rename(tmp.c_str(), path.c_str()) != 0) {
    std::remove(tmp.c_str());
    return MakeError(Code::io_failure, "WriteRestartFile", "cannot move the record to " + path);
  }
  return Status::Ok();
}

Result<MeridianRestart> ReadRestartFile(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  if (!f) return MakeError(Code::io_failure, "ReadRestartFile", "cannot open " + path);
  std::vector<std::uint8_t> bytes((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
  if (f.bad()) return MakeError(Code::io_failure, "ReadRestartFile", "read error on " + path);
  return DecodeRestart(bytes);
}

}  // namespace AMPS::MHD
