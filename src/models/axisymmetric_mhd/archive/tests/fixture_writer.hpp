// tests/fixture_writer.hpp -- writes the keyed fixture (fixture_values.hpp)
// through the production writer (amps_mhd/writer.hpp).  Included only by
// test programs that link the writer.
#pragma once

#include <cstdint>
#include <list>
#include <string>
#include <vector>

#include "amps_mhd/writer.hpp"
#include "fixture_values.hpp"

namespace amhd_archive_test {

inline AMPS::MHD::Archive::SeriesHeader FixtureHeader(const FixtureSpec& s) {
  AMPS::MHD::Archive::SeriesHeader h;
  h.run_id = s.run_id;
  h.code_revision = "1dfd438+dirty";
  h.code_tree_digest = "1111111111111111111111111111111111111111111111111111111111111111";
  h.compiler = "g++ 9.4.0 -O3 -fno-fast-math -ffp-contract=off";
  h.frame = "controlled-inertial";
  h.origin = "controlled";
  h.clock = "synthetic-si-seconds";
  h.nr = s.nr;
  h.ntheta = s.ntheta;
  h.tag_names = s.tags;
  h.gamma = 5.0 / 3.0;
  h.mu0_H_m = 1.25663706212e-6;
  h.potential = "none";
  h.eos = "ideal-gamma-1";
  h.composition = "unspecified";
  h.capabilities = s.capabilities;
  return h;
}

inline AMPS::MHD::Archive::CutHeader FixtureCutHeader(const FixtureSpec& s, std::uint64_t c) {
  AMPS::MHD::Archive::CutHeader h;
  h.ordinal = c;
  h.elapsed_s = s.elapsed_s[c];
  h.accepted_steps = FixtureSteps(c);
  h.generation = FixtureGeneration(c);
  h.scope = s.scopes.empty() ? std::string("full") : s.scopes[c];
  h.capability_mask = s.capability_masks[c];
  h.dt_s = c == 0 ? 0.0 : 0.125;
  h.cfl = c == 0 ? 0.0 : 0.35;
  h.min_rho_kg_m3 = 1.0e-14;
  h.min_p_Pa = 2.5e-7;
  h.max_div_b_residual = 0.0;
  h.fallbacks_total = c;
  h.rejections_total = 2 * c;
  return h;
}

// The arrays of one cut.  The values live in `storage` (stable addresses);
// the returned views point into it.
struct FixtureCutStorage {
  std::list<std::vector<double>> f64;
  std::list<std::vector<std::uint8_t>> u8;
  std::list<std::vector<std::uint32_t>> u32;
};

inline std::vector<AMPS::MHD::Archive::ArrayRef> FixtureCutArrays(const FixtureSpec& s, std::uint64_t c,
                                                                  FixtureCutStorage* storage) {
  using AMPS::MHD::Archive::ArrayRef;
  const std::vector<AMPS::MHD::Archive::RecordRule> rules = [&s]() {
    AMPS::MHD::Archive::SeriesInfo info;
    info.nr = s.nr;
    info.ntheta = s.ntheta;
    info.tag_names = s.tags;
    return AMPS::MHD::Archive::CutRecordRules(info);
  }();
  std::vector<ArrayRef> arrays;
  const std::vector<std::string> f64_names = FixtureF64Names(s, c);
  for (const AMPS::MHD::Archive::RecordRule& rule : rules) {
    if (rule.kind != AMPS::MHD::Archive::Kind::array) continue;
    const std::string name = rule.file_name.substr(0, rule.file_name.size() - 4);
    if (rule.dtype == AMPS::MHD::Archive::DType::f64) {
      bool wanted = false;
      for (const std::string& n : f64_names) wanted = wanted || n == name;
      if (!wanted) continue;
      storage->f64.push_back(FixtureF64(s, c, name));
      arrays.push_back(ArrayRef::F64(name, rule.shape, rule.unit, storage->f64.back()));
    } else if (rule.dtype == AMPS::MHD::Archive::DType::u8) {
      storage->u8.push_back(FixtureU8(s, c, name));
      arrays.push_back(ArrayRef::U8(name, rule.shape, rule.unit, storage->u8.back()));
    } else if (rule.dtype == AMPS::MHD::Archive::DType::u32) {
      storage->u32.push_back(FixtureU32(s, c, name));
      arrays.push_back(ArrayRef::U32(name, rule.shape, rule.unit, storage->u32.back()));
    }
  }
  return arrays;
}

// Start the fixture series and append every cut; the caller publishes.
inline AMPS::MHD::Result<AMPS::MHD::Archive::SeriesWriter> BeginFixture(
    const std::string& directory, const FixtureSpec& s,
    const AMPS::MHD::Archive::WriterOptions& options = AMPS::MHD::Archive::WriterOptions()) {
  using namespace AMPS::MHD::Archive;
  AMPS::MHD::Result<SeriesWriter> writer = SeriesWriter::Create(
      directory, FixtureHeader(s), FixtureConfig(s), FixtureRFace(s), FixtureThetaFace(s), options);
  if (!writer.ok()) return writer;
  for (std::uint64_t c = 0; c < s.cuts(); ++c) {
    FixtureCutStorage storage;
    const std::vector<ArrayRef> arrays = FixtureCutArrays(s, c, &storage);
    const AMPS::MHD::Status appended =
        writer.value().AppendCut(FixtureCutHeader(s, c), arrays, FixtureLedger(s, c));
    if (!appended.ok()) return appended.error();
  }
  if (s.tracks) {
    for (const char* name : {"surfaces", "limits"}) {
      const AMPS::MHD::Status added = writer.value().AddTrackTable(name, FixtureTrack(name));
      if (!added.ok()) return added.error();
    }
  }
  return writer;
}

// Write and publish the fixture; returns the archive identity.
inline AMPS::MHD::Result<std::string> WriteFixture(
    const std::string& directory, const FixtureSpec& s,
    const AMPS::MHD::Archive::WriterOptions& options = AMPS::MHD::Archive::WriterOptions()) {
  AMPS::MHD::Result<AMPS::MHD::Archive::SeriesWriter> writer = BeginFixture(directory, s, options);
  if (!writer.ok()) return writer.error();
  return writer.value().Publish();
}

}  // namespace amhd_archive_test
