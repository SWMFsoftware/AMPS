// tests/test_roundtrip.cpp -- a small synthetic series written by the
// production writer and read back by the production reader, bit for bit
// (proposal E3: "Round-trip all series arrays").
//
//   amhd-test-archive-roundtrip --scratch <directory>
//
// The fixture (fixture_values.hpp) has 3 x 2 cells, one mass tag, three
// cuts at 0, 10 and 20 s (cuts 0 and 2 carry the derived caches), a ledger
// per cut and both track tables; it occupies a few kilobytes.
//
// Oracles
//   * values: regenerated from the fixture key, never read from a stored file;
//   * bytes on disk: a little-endian encoder written in this file;
//   * text and digests: literal text written here and the independent
//     re-implementation of the digest rules in forge.hpp;
//   * geometry: the closed forms of proposal section 5 evaluated directly in
//     long double (the reader evaluates factored forms in double), and the
//     analytic totals (4 pi / 3)(r_N^3 - r_0^3) and 4 pi r^2;
//   * flux imbalance: the fixture's face fluxes are differences of an
//     integer corner function, so every cell sums to exactly zero.
//
// These are format fixtures; no number here is evidence about the solver.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <thread>
#include <vector>

#include "amps_mhd/reader.hpp"
#include "amps_mhd/writer.hpp"
#include "fixture_writer.hpp"
#include "forge.hpp"
#include "test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::Archive;
using namespace amhd_archive_test;

namespace {

// Little-endian bytes of binary64 values, written independently of the codec.
std::string LittleEndian(const std::vector<double>& values) {
  std::string out;
  for (double value : values) {
    std::uint64_t bits = 0;
    std::memcpy(&bits, &value, sizeof bits);
    for (int b = 0; b < 8; ++b) out.push_back(static_cast<char>((bits >> (8 * b)) & 0xffu));
  }
  return out;
}

std::string LittleEndian32(const std::vector<std::uint32_t>& values) {
  std::string out;
  for (std::uint32_t value : values) {
    for (int b = 0; b < 4; ++b) out.push_back(static_cast<char>((value >> (8 * b)) & 0xffu));
  }
  return out;
}

bool SameBits(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) return false;
  for (std::size_t k = 0; k < a.size(); ++k) {
    if (Bits(a[k]) != Bits(b[k])) return false;
  }
  return true;
}

double RelativeError(double measured, long double exact) {
  if (exact == 0.0L) return measured == 0.0 ? 0.0 : 1.0;
  return static_cast<double>(fabsl((static_cast<long double>(measured) - exact) / exact));
}

}  // namespace

int main(int argc, char** argv) {
  std::vector<std::string> args;
  if (!ParseArgs(argc, argv, {"--scratch"}, &args)) return 2;
  const std::string scratch = args[0];
  Checker check;
  if (!FreshDirectory(scratch)) {
    std::fprintf(stderr, "cannot create the scratch directory %s\n", scratch.c_str());
    return 2;
  }

  const FixtureSpec spec;
  const std::string dir = scratch + "/series";
  const Result<std::string> written = WriteFixture(dir, spec);
  if (!check.Accepted("write.publish", written)) return check.Finish("amhd-test-archive-roundtrip");
  const std::string identity = written.value();

  // =========================================================================
  // The published directory (C1 layout)
  // =========================================================================
  check.Equal("layout.scratch_holds_only_the_archive", std::to_string(ListNames(scratch).size()) + ":" +
                                                           (ListNames(scratch).empty() ? "" : ListNames(scratch)[0]),
              "1:series");
  {
    const std::vector<std::string> names = ListNames(dir);
    std::string joined;
    for (const std::string& name : names) joined += name + " ";
    check.Equal("layout.root_entries", joined, "SEALED config.txt epochs grid index.tsv series.txt tracks ");
    joined.clear();
    for (const std::string& name : ListNames(dir + "/epochs")) joined += name + " ";
    check.Equal("layout.cut_directories", joined, "0000000000 0000000001 0000000002 ");
    joined.clear();
    for (const std::string& name : ListNames(dir + "/grid")) joined += name + " ";
    check.Equal("layout.grid_entries", joined, "r_face_m.bin theta_face_rad.bin ");
    joined.clear();
    for (const std::string& name : ListNames(dir + "/tracks")) joined += name + " ";
    check.Equal("layout.track_entries", joined, "limits.tsv surfaces.tsv ");
    joined.clear();
    for (const std::string& name : ListNames(dir + "/epochs/0000000001")) joined += name + " ";
    check.Equal("layout.cut_without_caches",
                joined,
                "epoch.txt etot.bin flags.bin flux_phi.bin flux_r.bin flux_theta.bin ledger.tsv lz.bin mass.bin "
                "pr.bin ptheta.bin region.bin tag_mass_0.bin valid.bin ");
  }

  // Identity and seal (C1: identity = SHA-256 of the exact series.txt bytes;
  // SEALED = that digest and a final LF).
  const std::string root_bytes = ReadFile(dir + "/series.txt");
  const std::string index_bytes = ReadFile(dir + "/index.tsv");
  check.Equal("identity.is_sha256_of_series_txt", identity, Sha256Hex(root_bytes));
  check.Equal("seal.is_identity_and_lf", ReadFile(dir + "/SEALED"), identity + "\n");

  // series.txt, every byte (C1 third bullet).  The two digests are computed
  // here from the files they describe.
  const std::vector<ForgeRow> rows = ForgeLoadIndex(dir);
  {
    const std::string expected =
        "basis=spherical-orthonormal-1\n"
        "capabilities=fluid magnetic tracks\n"
        "clock=synthetic-si-seconds\n"
        "code_revision=1dfd438+dirty\n"
        "code_tree_digest=1111111111111111111111111111111111111111111111111111111111111111\n"
        "compiler=g++ 9.4.0 -O3 -fno-fast-math -ffp-contract=off\n"
        "composition=unspecified\n"
        "config_digest=" + Sha256Hex(FixtureConfig(spec)) + "\n"
        "conversion=fixed-inertial-1\n"
        "coverage_begin_s=0\n"
        "coverage_end_s=20\n"
        "cuts=3\n"
        "dimensions=3 2\n"
        "eos=ideal-gamma-1\n"
        "frame=controlled-inertial\n"
        "gamma=1.6666666666666667\n"
        "geometry=spherical-axisymmetric\n"
        "handedness=right\n"
        "index_digest=" + Sha256Hex(index_bytes) + "\n"
        "mu0_H_m=1.2566370621199999e-06\n"
        "origin=controlled\n"
        "potential=none\n"
        "run_id=fixture-a\n"
        "schema=amhd-series-1\n"
        "tag_names=ejecta\n"
        "triad=1 0 0 0 1 0 0 0 1\n"
        "units=SI\n";
    check.Equal("series_txt.exact_bytes", root_bytes, expected);
  }
  // epoch.txt of cut 1, every byte (C2).
  {
    const std::string expected =
        "accepted_steps=10\n"
        "capability_mask=7\n"
        "cfl=0.34999999999999998\n"
        "dt_s=0.125\n"
        "elapsed_s=10\n"
        "fallbacks_total=1\n"
        "generation=110\n"
        "grid_digest=" + ForgeRowsDigest(rows, "grid/") + "\n"
        "max_div_b_residual=0\n"
        "min_p_Pa=2.4999999999999999e-07\n"
        "min_rho_kg_m3=1e-14\n"
        "ordinal=1\n"
        "origin=controlled\n"
        "predecessor_digest=" + ForgeRowsDigest(rows, "epochs/0000000000/") + "\n"
        "rejections_total=2\n"
        "scope=full\n";
    check.Equal("epoch_txt.exact_bytes", ReadFile(dir + "/epochs/0000000001/epoch.txt"), expected);
    check.Equal("epoch_txt.first_cut_has_zero_predecessor",
                ForgeGetMeta(dir + "/epochs/0000000000/epoch.txt", "predecessor_digest"), ForgeZeroDigest());
  }

  // index.tsv (C1 second bullet): header, sorted unique rows, and for every
  // row the size and SHA-256 of the file it names; nothing else on disk.
  {
    check.True("index.header", index_bytes.compare(0, std::strlen(ForgeHeader()), ForgeHeader()) == 0,
               "path kind dtype shape unit bytes sha256, tab separated");
    check.Equal("index.reformats_identically", ForgeIndexText(rows), index_bytes);
    bool sorted = true, hashes = true, sizes = true;
    for (std::size_t k = 0; k < rows.size(); ++k) {
      if (k > 0 && !(rows[k - 1].path < rows[k].path)) sorted = false;
      const std::string bytes = ReadFile(dir + "/" + rows[k].path);
      if (std::to_string(bytes.size()) != rows[k].bytes) sizes = false;
      if (Sha256Hex(bytes) != rows[k].sha256) hashes = false;
    }
    check.True("index.rows_sorted_unique", sorted, "strictly ascending paths");
    check.True("index.byte_counts_match_files", sizes, "bytes column equals each file size");
    check.True("index.hashes_match_files", hashes, "sha256 column equals each file hash");
    std::size_t files = 0;
    std::error_code ec;
    for (fs::recursive_directory_iterator it(dir, ec), end; !ec && it != end; it.increment(ec)) {
      if (it->is_regular_file(ec)) ++files;
    }
    // 2 grid + config + 2 tracks + cuts (14 + 7 caches twice) = 61 records.
    check.Equal("index.row_count", std::to_string(rows.size()), "61");
    check.Equal("index.every_file_listed", std::to_string(files), std::to_string(rows.size() + 3));
    const ForgeRow* mass = nullptr;
    for (const ForgeRow& row : rows) {
      if (row.path == "epochs/0000000002/mass.bin") mass = &row;
    }
    check.Equal("index.array_row_text",
                mass == nullptr ? "absent" : mass->kind + "|" + mass->dtype + "|" + mass->shape + "|" +
                                                 mass->unit + "|" + mass->bytes,
                "array|f64|3,2|kg|48");
  }

  // The digests of the writer agree with the independent implementation:
  // re-deriving every digest of the untouched archive changes no byte.
  {
    const std::string copy = scratch + "/forge-copy";
    CopyTree(dir, copy);
    const std::string forged_identity = ForgeSealTree(copy);
    check.Equal("forge.no_op_on_pristine_archive", TreeDigest(copy) + " " + forged_identity,
                TreeDigest(dir) + " " + identity);
    RemoveTree(copy);
  }

  // Raw bytes on disk: little-endian binary64, storage order k = i*Ntheta+j.
  check.Equal("bytes.mass_cut1_little_endian", Sha256Hex(ReadFile(dir + "/epochs/0000000001/mass.bin")),
              Sha256Hex(LittleEndian(FixtureF64(spec, 1, "mass"))));
  check.Equal("bytes.B_cut2_little_endian", Sha256Hex(ReadFile(dir + "/epochs/0000000002/B.bin")),
              Sha256Hex(LittleEndian(FixtureF64(spec, 2, "B"))));
  check.Equal("bytes.r_face_little_endian", Sha256Hex(ReadFile(dir + "/grid/r_face_m.bin")),
              Sha256Hex(LittleEndian(FixtureRFace(spec))));
  check.Equal("bytes.flags_cut0_little_endian", Sha256Hex(ReadFile(dir + "/epochs/0000000000/flags.bin")),
              Sha256Hex(LittleEndian32(FixtureU32(spec, 0, "flags"))));
  {
    const std::vector<std::uint8_t> region = FixtureU8(spec, 0, "region");
    check.Equal("bytes.region_cut0", Sha256Hex(ReadFile(dir + "/epochs/0000000000/region.bin")),
                Sha256Hex(std::string(region.begin(), region.end())));
  }
  check.Equal("bytes.config_txt", ReadFile(dir + "/config.txt"), FixtureConfig(spec));
  check.Equal("bytes.ledger_cut2", ReadFile(dir + "/epochs/0000000002/ledger.tsv"), FixtureLedger(spec, 2));

  // =========================================================================
  // Reader
  // =========================================================================
  Result<Series> opened = Series::Open(dir, identity, kSeriesSchema);
  if (!check.Accepted("read.open", opened)) return check.Finish("amhd-test-archive-roundtrip");
  const Series& series = opened.value();
  const SeriesInfo& info = series.info();
  check.Equal("read.identity", series.identity(), identity);
  check.True("read.series_info",
             info.schema == "amhd-series-1" && info.units == "SI" && info.run_id == "fixture-a" &&
                 info.cuts == 3 && info.nr == 3 && info.ntheta == 2 && info.geometry == "spherical-axisymmetric" &&
                 info.basis == "spherical-orthonormal-1" && info.frame == "controlled-inertial" &&
                 info.origin == "controlled" && info.clock == "synthetic-si-seconds" &&
                 info.conversion == "fixed-inertial-1" && info.handedness == "right" &&
                 info.tag_names == spec.tags && info.capabilities == spec.capabilities &&
                 Bits(info.gamma) == Bits(5.0 / 3.0) && Bits(info.mu0_H_m) == Bits(1.25663706212e-6) &&
                 info.potential == "none" && info.eos == "ideal-gamma-1" && info.composition == "unspecified" &&
                 info.coverage_begin_s == 0.0 && info.coverage_end_s == 20.0 &&
                 info.code_revision == "1dfd438+dirty" &&
                 info.compiler == "g++ 9.4.0 -O3 -fno-fast-math -ffp-contract=off" &&
                 info.triad == (std::array<double, 9>{{1, 0, 0, 0, 1, 0, 0, 0, 1}}),
             "every member of series.txt as written");
  check.Equal("read.grid_digest", series.grid_digest(), ForgeRowsDigest(rows, "grid/"));
  {
    Result<TextPtr> config = series.Config();
    check.True("read.config_text", config.ok() && *config.value() == FixtureConfig(spec), "config.txt bytes");
    for (const char* name : {"surfaces", "limits"}) {
      Result<TextPtr> track = series.bundle().ReadText(std::string("tracks/") + name + ".tsv");
      check.True(std::string("read.track_table_") + name, track.ok() && *track.value() == FixtureTrack(name),
                 "tracks table bytes (stored and hashed; content rules deferred)");
    }
  }

  // Cut metadata and digests.
  for (std::uint64_t c = 0; c < spec.cuts(); ++c) {
    Result<CutInfo> cut = series.Cut(c);
    const CutHeader h = FixtureCutHeader(spec, c);
    check.True("read.cut_" + std::to_string(c) + "_metadata",
               cut.ok() && cut.value().ordinal == c && Bits(cut.value().elapsed_s) == Bits(h.elapsed_s) &&
                   cut.value().accepted_steps == h.accepted_steps && cut.value().generation == h.generation &&
                   cut.value().scope == "full" && cut.value().capability_mask == 7 &&
                   Bits(cut.value().dt_s) == Bits(h.dt_s) && Bits(cut.value().cfl) == Bits(h.cfl) &&
                   Bits(cut.value().min_rho_kg_m3) == Bits(1.0e-14) && Bits(cut.value().min_p_Pa) == Bits(2.5e-7) &&
                   cut.value().max_div_b_residual == 0.0 && cut.value().fallbacks_total == c &&
                   cut.value().rejections_total == 2 * c && cut.value().origin == "controlled" &&
                   cut.value().grid_digest == series.grid_digest(),
               "every member of epoch.txt as written");
    Result<std::string> digest = series.CutDigest(c);
    check.Equal("read.cut_" + std::to_string(c) + "_digest", digest.ok() ? digest.value() : "error",
                ForgeRowsDigest(rows, ForgeCutDirectory(c) + "/"));
  }
  check.Refused("read.cut_beyond_series", series.Cut(3), Code::missing_coverage, {"3 cuts"});

  // Every array of every cut, bit for bit, through a covering window.
  Result<Window> window = series.Cover(0.0, 20.0, Uses());
  if (!check.Accepted("read.cover_whole_series", window)) return check.Finish("amhd-test-archive-roundtrip");
  for (std::uint64_t c = 0; c < spec.cuts(); ++c) {
    std::size_t arrays_ok = 0, arrays = 0;
    std::string first_bad;
    for (const std::string& name : FixtureF64Names(spec, c)) {
      ++arrays;
      Result<ArrayPtr> array = window.value().Read(c, name);
      const std::vector<double> expected = FixtureF64(spec, c, name);
      const bool vector3 = name == "v" || name == "B";
      std::vector<std::uint64_t> shape = {3, 2};
      if (name == "flux_r") shape = {4, 2};
      if (name == "flux_theta") shape = {3, 3};
      if (vector3) shape = {3, 2, 3};
      if (array.ok() && array.value()->f64() != nullptr && SameBits(*array.value()->f64(), expected) &&
          array.value()->shape() == shape && array.value()->count() == expected.size() &&
          array.value()->dtype() == DType::f64 && array.value()->u8() == nullptr) {
        ++arrays_ok;
      } else if (first_bad.empty()) {
        first_bad = name + (array.ok() ? " differs" : ": " + array.error().Describe());
      }
    }
    for (const char* name : {"region", "valid"}) {
      ++arrays;
      Result<ArrayPtr> array = window.value().Read(c, name);
      if (array.ok() && array.value()->u8() != nullptr && *array.value()->u8() == FixtureU8(spec, c, name) &&
          array.value()->unit() == "1" && array.value()->f64() == nullptr) {
        ++arrays_ok;
      } else if (first_bad.empty()) {
        first_bad = name;
      }
    }
    {
      ++arrays;
      Result<ArrayPtr> array = window.value().Read(c, "flags");
      if (array.ok() && array.value()->u32() != nullptr && *array.value()->u32() == FixtureU32(spec, c, "flags")) {
        ++arrays_ok;
      } else if (first_bad.empty()) {
        first_bad = "flags";
      }
    }
    check.Report("read.cut_" + std::to_string(c) + "_arrays_bit_for_bit", arrays_ok == arrays,
                 std::to_string(arrays_ok) + " of " + std::to_string(arrays) + " arrays identical" +
                     (first_bad.empty() ? "" : " (first: " + first_bad + ")"),
                 std::to_string(spec.caches[c] ? 19 : 12) + " of " + std::to_string(spec.caches[c] ? 19 : 12) +
                     " arrays identical");
    Result<TextPtr> ledger = window.value().Ledger(c);
    check.True("read.cut_" + std::to_string(c) + "_ledger", ledger.ok() && *ledger.value() == FixtureLedger(spec, c),
               "ledger.tsv bytes");
  }
  {
    Result<ArrayPtr> mass = window.value().Read(1, "mass");
    check.True("read.array_unit_and_path", mass.ok() && mass.value()->unit() == "kg" &&
                                               mass.value()->path() == "epochs/0000000001/mass.bin",
               "unit kg, path epochs/0000000001/mass.bin");
    Result<ArrayPtr> v = window.value().Read(0, "v");
    check.True("read.vector_cache_unit", v.ok() && v.value()->unit() == "m/s", "unit m/s");
  }
  // Optional caches: present in cuts 0 and 2 only.
  check.True("read.caches_present_where_written",
             window.value().Has(0, "rho") && !window.value().Has(1, "rho") && window.value().Has(2, "B") &&
                 window.value().Has(1, "mass") && !window.value().Has(1, "nonsense"),
             "rho in cut 0, not in cut 1; B in cut 2");
  check.Refused("read.absent_cache_is_missing_coverage", window.value().Read(1, "rho"), Code::missing_coverage,
                {"rho", "cut: 1"});
  check.Refused("read.unknown_array_name", window.value().Read(1, "nonsense"), Code::invalid_input, {"nonsense"});
  {
    Result<std::vector<std::string>> names = series.CutArrays(1);
    std::string joined;
    if (names.ok()) {
      for (const std::string& name : names.value()) joined += name + " ";
    }
    check.Equal("read.cut_array_names", joined,
                "etot flags flux_phi flux_r flux_theta lz mass pr ptheta region tag_mass_0 valid ");
  }

  // =========================================================================
  // Geometry recomputed by the reader (C3; formulas of section 5)
  // =========================================================================
  {
    const Geometry& g = series.geometry();
    const std::vector<double> r = FixtureRFace(spec), theta = FixtureThetaFace(spec);
    check.True("geometry.coordinates_bit_for_bit", SameBits(g.r_face_m, r) && SameBits(g.theta_face_rad, theta),
               "stored face coordinates");
    const long double pi = 3.14159265358979323846264338327950288L;
    // The stored last angle is the binary64 nearest to pi; the oracle uses
    // the stored coordinates exactly as the reader must.
    double worst_volume = 0.0, worst_ar = 0.0, worst_at = 0.0, worst_aphi = 0.0;
    long double total_volume = 0.0L;
    for (std::size_t i = 0; i < 3; ++i) {
      const long double rm = r[i], rp = r[i + 1];
      for (std::size_t j = 0; j < 2; ++j) {
        const long double tm = theta[j], tp = theta[j + 1];
        const long double volume = (2.0L * pi / 3.0L) * (rp * rp * rp - rm * rm * rm) * (cosl(tm) - cosl(tp));
        worst_volume = std::max(worst_volume, RelativeError(g.volume_m3[i * 2 + j], volume));
        total_volume += volume;
        const long double aphi = 0.5L * (rp * rp - rm * rm) * (tp - tm);
        worst_aphi = std::max(worst_aphi, RelativeError(g.area_phi_m2[i * 2 + j], aphi));
      }
      // Interior angular face j = 1 (theta = pi/2).
      const long double at = pi * (rp * rp - rm * rm) * sinl(static_cast<long double>(theta[1]));
      worst_at = std::max(worst_at, RelativeError(g.area_theta_m2[i * 3 + 1], at));
    }
    for (std::size_t i = 0; i <= 3; ++i) {
      for (std::size_t j = 0; j < 2; ++j) {
        const long double ar = 2.0L * pi * static_cast<long double>(r[i]) * r[i] *
                               (cosl(static_cast<long double>(theta[j])) - cosl(static_cast<long double>(theta[j + 1])));
        worst_ar = std::max(worst_ar, RelativeError(g.area_r_m2[i * 2 + j], ar));
      }
    }
    // Tolerance 1e-14: a handful of binary64 roundings (each <= 1.2e-16)
    // through the products of the factored forms.
    const double tol = 1.0e-14;
    check.Report("geometry.cell_volumes", worst_volume <= tol, "max relative error " + Num(worst_volume),
                 "<= 1e-14 against (2 pi/3)(r+^3 - r-^3)(cos t- - cos t+)");
    check.Report("geometry.radial_face_areas", worst_ar <= tol, "max relative error " + Num(worst_ar),
                 "<= 1e-14 against 2 pi r^2 (cos t- - cos t+)");
    check.Report("geometry.angular_face_areas", worst_at <= tol, "max relative error " + Num(worst_at),
                 "<= 1e-14 against pi (r+^2 - r-^2) sin t");
    check.Report("geometry.meridional_areas", worst_aphi <= tol, "max relative error " + Num(worst_aphi),
                 "<= 1e-14 against (r+^2 - r-^2)(t+ - t-)/2");
    // Analytic totals of a full shell, theta from 0 to pi.
    double sum_volume = 0.0;
    for (double v : g.volume_m3) sum_volume += v;
    const long double r0 = r[0], rn = r[3];
    const long double shell = (4.0L * pi / 3.0L) * (rn * rn * rn - r0 * r0 * r0);
    check.Report("geometry.total_volume_of_shell", RelativeError(sum_volume, shell) <= tol,
                 "relative error " + Num(RelativeError(sum_volume, shell)), "<= 1e-14 against (4 pi/3)(r_N^3 - r_0^3)");
    check.Report("geometry.oracle_self_consistency", RelativeError(static_cast<double>(total_volume), shell) <= tol,
                 "relative error " + Num(RelativeError(static_cast<double>(total_volume), shell)),
                 "<= 1e-14 (sum of the oracle cells is the shell)");
    double worst_sphere = 0.0;
    for (std::size_t i = 0; i <= 3; ++i) {
      const double sum = g.area_r_m2[i * 2] + g.area_r_m2[i * 2 + 1];
      worst_sphere = std::max(worst_sphere, RelativeError(sum, 4.0L * pi * static_cast<long double>(r[i]) * r[i]));
    }
    check.Report("geometry.sphere_area", worst_sphere <= tol, "max relative error " + Num(worst_sphere),
                 "<= 1e-14 against 4 pi r^2");
    // Collapsed faces on the axis have exactly zero area (section 11).
    bool axis_zero = true;
    for (std::size_t i = 0; i < 3; ++i) {
      if (g.area_theta_m2[i * 3 + 0] != 0.0 || g.area_theta_m2[i * 3 + 2] != 0.0) axis_zero = false;
    }
    check.True("geometry.exact_zero_area_on_axis", axis_zero, "A_theta == 0 exactly at theta = 0 and theta = pi");
    check.True("geometry.sizes", g.nr == 3 && g.ntheta == 2 && g.volume_m3.size() == 6 && g.area_r_m2.size() == 8 &&
                                     g.area_theta_m2.size() == 9 && g.area_phi_m2.size() == 6,
               "Nr x Ntheta, (Nr+1) x Ntheta, Nr x (Ntheta+1)");
  }

  // =========================================================================
  // Magnetic flux imbalance (C3: "Recompute ... per-cell flux imbalance",
  // "check magnetic flux imbalance against the caller's limit")
  // =========================================================================
  for (std::uint64_t c = 0; c < spec.cuts(); ++c) {
    Result<FluxImbalance> flux = window.value().MeasureFluxImbalance(c);
    check.True("flux.cut_" + std::to_string(c) + "_exactly_balanced",
               flux.ok() && flux.value().max_relative == 0.0 && flux.value().scale_Wb > 0.0 &&
                   flux.value().ordinal == c,
               "max relative imbalance == 0 with a non-zero flux scale");
    check.Accepted("flux.cut_" + std::to_string(c) + "_passes_zero_limit", window.value().CheckFluxImbalance(c, 0.0));
  }
  check.Refused("flux.limit_nan_refused",
                window.value().CheckFluxImbalance(0, std::numeric_limits<double>::quiet_NaN()), Code::invalid_input,
                {"limit"});
  check.Refused("flux.limit_negative_refused", window.value().CheckFluxImbalance(0, -1.0), Code::invalid_input,
                {"limit"});
  {
    // Negative control: 0.5 Wb added to flux_r(1,0) of cut 1 unbalances the
    // two cells that share the face, (0,0) and (1,0).
    FixtureSpec broken = spec;
    broken.run_id = "fixture-broken-flux";
    broken.break_flux_cut = 1;
    broken.break_flux_Wb = 0.5;
    const std::string broken_dir = scratch + "/broken-flux";
    const Result<std::string> broken_identity = WriteFixture(broken_dir, broken);
    check.Accepted("flux.control_archive_written", broken_identity);
    if (broken_identity.ok()) {
      Result<Series> broken_series = Series::Open(broken_dir, broken_identity.value(), kSeriesSchema);
      check.Accepted("flux.control_archive_opens", broken_series);
      if (broken_series.ok()) {
        Result<Window> w = broken_series.value().Cover(0.0, 20.0, Uses());
        // Independent expectation from the fixture's own fluxes.
        const std::vector<double> fr = FixtureF64(broken, 1, "flux_r"), ft = FixtureF64(broken, 1, "flux_theta");
        double expected = 0.0;
        std::uint64_t expected_i = 0, expected_j = 0;
        for (std::uint64_t i = 0; i < 3; ++i) {
          for (std::uint64_t j = 0; j < 2; ++j) {
            const double s = (fr[(i + 1) * 2 + j] - fr[i * 2 + j]) + (ft[i * 3 + j + 1] - ft[i * 3 + j]);
            const double a = std::fabs(fr[(i + 1) * 2 + j]) + std::fabs(fr[i * 2 + j]) +
                             std::fabs(ft[i * 3 + j + 1]) + std::fabs(ft[i * 3 + j]);
            const double relative = a > 0.0 ? std::fabs(s) / a : 0.0;
            if (relative > expected) {
              expected = relative;
              expected_i = i;
              expected_j = j;
            }
          }
        }
        if (w.ok()) {
          Result<FluxImbalance> flux = w.value().MeasureFluxImbalance(1);
          check.Report("flux.control_measured",
                       flux.ok() && expected > 0.0 && Bits(flux.value().max_relative) == Bits(expected) &&
                           flux.value().i == expected_i && flux.value().j == expected_j &&
                           std::fabs(flux.value().signed_sum_Wb) == 0.5,
                       flux.ok() ? Num(flux.value().max_relative) + " at (" + std::to_string(flux.value().i) + "," +
                                       std::to_string(flux.value().j) + "), |S| = " +
                                       Num(std::fabs(flux.value().signed_sum_Wb)) + " Wb"
                                 : flux.error().Describe(),
                       Num(expected) + " at (" + std::to_string(expected_i) + "," + std::to_string(expected_j) +
                           "), |S| = 0.5 Wb");
          check.Refused("flux.control_refused_above_limit", w.value().CheckFluxImbalance(1, 0.5 * expected),
                        Code::nonphysical, {"flux imbalance", "exceeds the limit", "cut: 1", "flux_r.bin"});
          check.Accepted("flux.control_accepted_at_limit", w.value().CheckFluxImbalance(1, expected));
          check.Accepted("flux.control_other_cut_balanced", w.value().CheckFluxImbalance(0, 0.0));
        }
        VerifyOptions gate;
        gate.gate_flux_imbalance = true;
        gate.max_flux_imbalance = 0.5 * expected;
        check.Refused("flux.verify_all_gate_refuses", broken_series.value().VerifyAll(gate), Code::nonphysical,
                      {"exceeds the limit"});
        Result<VerifyReport> ungated = broken_series.value().VerifyAll(VerifyOptions());
        check.True("flux.verify_all_reports_without_gate",
                   ungated.ok() && !ungated.value().flux_gated && ungated.value().worst_flux.ordinal == 1 &&
                       Bits(ungated.value().worst_flux.max_relative) == Bits(expected),
                   "ungated verification passes and reports the measured maximum of cut 1");
      }
    }
    RemoveTree(broken_dir);
  }

  // =========================================================================
  // Whole-archive verification
  // =========================================================================
  {
    Result<VerifyReport> report = series.VerifyAll(VerifyOptions());
    std::uint64_t bytes = 0;
    for (const ForgeRow& row : rows) bytes += std::strtoull(row.bytes.c_str(), nullptr, 10);
    check.True("verify_all.counts",
               report.ok() && report.value().records == 61 && report.value().bytes == bytes &&
                   report.value().cuts.size() == 3 && report.value().cuts[0].records == 21 &&
                   report.value().cuts[1].records == 14 && report.value().cuts[2].records == 21,
               "61 records, the byte total of the inventory, 21/14/21 records per cut");
  }

  // =========================================================================
  // Bounded per-reader cache, immutable shared buffers, no global state (C3)
  // =========================================================================
  {
    ReaderOptions small;
    small.cache_bytes = 100;  // room for two 48-byte arrays
    Result<Series> a = Series::Open(dir, identity, kSeriesSchema, small);
    Result<Series> b = Series::Open(dir, identity, kSeriesSchema, small);
    if (check.Accepted("cache.open_two_readers", a) && b.ok()) {
      Result<Window> wa = a.value().Cover(0.0, 20.0, Uses());
      const CacheStats start = a.value().bundle().cache_stats();
      Result<ArrayPtr> first = wa.value().Read(1, "mass");
      Result<ArrayPtr> again = wa.value().Read(1, "mass");
      const CacheStats after_two = a.value().bundle().cache_stats();
      check.True("cache.second_read_is_a_hit",
                 first.ok() && again.ok() && first.value().get() == again.value().get() &&
                     after_two.hits == start.hits + 1 && after_two.misses == start.misses + 1,
                 "same immutable buffer, one miss then one hit");
      Result<ArrayPtr> pr = wa.value().Read(1, "pr");
      Result<ArrayPtr> etot = wa.value().Read(1, "etot");
      Result<ArrayPtr> lz = wa.value().Read(1, "lz");
      const CacheStats full = a.value().bundle().cache_stats();
      check.Report("cache.bounded", full.bytes <= 100 && full.entries <= 2 && full.evictions >= 2,
                   std::to_string(full.bytes) + " bytes, " + std::to_string(full.entries) + " entries, " +
                       std::to_string(full.evictions) + " evictions",
                   "<= 100 bytes, <= 2 entries, >= 2 evictions after four 48-byte arrays");
      // A buffer handed out stays valid and unchanged after its eviction.
      check.True("cache.evicted_buffer_still_valid",
                 first.ok() && SameBits(*first.value()->f64(), FixtureF64(spec, 1, "mass")),
                 "the caller's shared buffer outlives the cache entry");
      Result<ArrayPtr> reread = wa.value().Read(1, "mass");
      check.True("cache.reread_after_eviction_is_verified_again",
                 reread.ok() && SameBits(*reread.value()->f64(), FixtureF64(spec, 1, "mass")) &&
                     a.value().bundle().cache_stats().misses == full.misses + 1,
                 "an evicted array is read and hash-checked again");
      // An array larger than the whole cache is returned but not kept.
      Result<ArrayPtr> big = wa.value().Read(0, "B");  // 144 bytes > 100
      const CacheStats after_big = a.value().bundle().cache_stats();
      check.True("cache.oversized_array_not_cached",
                 big.ok() && SameBits(*big.value()->f64(), FixtureF64(spec, 0, "B")) && after_big.bytes <= 100,
                 "returned intact, cache still within its bound");
      // Reader b was never asked for a cut array: its cache is its own.
      const CacheStats other = b.value().bundle().cache_stats();
      check.Report("cache.per_reader_no_global_state", other.hits == 0 && other.bytes <= 100 &&
                                                           other.misses == start.misses,
                   "second reader: " + std::to_string(other.hits) + " hits, " + std::to_string(other.misses) +
                       " misses",
                   "0 hits, " + std::to_string(start.misses) + " misses (unchanged by the first reader)");
      (void)pr;
      (void)etot;
      (void)lz;
    }
    ReaderOptions none;
    none.cache_bytes = 0;
    Result<Series> c = Series::Open(dir, identity, kSeriesSchema, none);
    if (check.Accepted("cache.open_with_zero_cache", c)) {
      Result<Window> wc = c.value().Cover(0.0, 20.0, Uses());
      Result<ArrayPtr> x = wc.value().Read(2, "etot");
      Result<ArrayPtr> y = wc.value().Read(2, "etot");
      const CacheStats stats = c.value().bundle().cache_stats();
      check.True("cache.zero_bound_keeps_nothing",
                 x.ok() && y.ok() && stats.bytes == 0 && stats.entries == 0 && stats.hits == 0 &&
                     SameBits(*y.value()->f64(), FixtureF64(spec, 2, "etot")),
                 "every read re-verifies; nothing retained");
    }
    // One reader used from several threads at once, with a cache that holds
    // two arrays, so that hits, misses and evictions interleave.  Every
    // thread must receive the stored bits; the bound must hold afterwards.
    // (This shows correct results under concurrent use.  It cannot prove the
    // absence of a data race: that needs a thread-sanitizer build, which is
    // listed as NOT RUN in the README.)
    {
      Result<Series> shared = Series::Open(dir, identity, kSeriesSchema, small);
      if (check.Accepted("threads.open_shared_reader", shared)) {
        const Result<Window> ws = shared.value().Cover(0.0, 20.0, Uses());
        if (check.Accepted("threads.cover", ws)) {
          const char* const names[] = {"mass", "pr", "ptheta", "lz", "etot", "flux_phi"};
          // Requests counted before the threads start (Open reads the two
          // grid arrays through the same cache).
          const CacheStats before = shared.value().bundle().cache_stats();
          const int thread_count = 4, rounds = 25;
          std::vector<std::uint64_t> good(thread_count, 0), bad(thread_count, 0);
          std::vector<std::thread> threads;
          for (int t = 0; t < thread_count; ++t) {
            threads.emplace_back([&, t]() {
              for (int round = 0; round < rounds; ++round) {
                for (std::uint64_t c = 0; c < spec.cuts(); ++c) {
                  // Different threads walk the names in different orders.
                  for (std::size_t n = 0; n < 6; ++n) {
                    const std::string name = names[(n + static_cast<std::size_t>(t)) % 6];
                    Result<ArrayPtr> array = ws.value().Read(c, name);
                    if (array.ok() && array.value()->f64() != nullptr &&
                        SameBits(*array.value()->f64(), FixtureF64(spec, c, name))) {
                      ++good[static_cast<std::size_t>(t)];
                    } else {
                      ++bad[static_cast<std::size_t>(t)];
                    }
                  }
                }
              }
            });
          }
          for (std::thread& thread : threads) thread.join();
          std::uint64_t total_good = 0, total_bad = 0;
          for (int t = 0; t < thread_count; ++t) {
            total_good += good[static_cast<std::size_t>(t)];
            total_bad += bad[static_cast<std::size_t>(t)];
          }
          const CacheStats stats = shared.value().bundle().cache_stats();
          // 4 threads x 25 rounds x 3 cuts x 6 arrays = 1800 reads.
          check.Report("threads.concurrent_reads_bit_for_bit", total_good == 1800 && total_bad == 0,
                       std::to_string(total_good) + " identical, " + std::to_string(total_bad) + " wrong",
                       "1800 identical, 0 wrong");
          const std::uint64_t requests = stats.hits + stats.misses - before.hits - before.misses;
          check.Report("threads.cache_bound_and_accounting",
                       stats.bytes <= 100 && stats.entries <= 2 && requests == 1800 &&
                           stats.evictions + stats.entries <= stats.misses,
                       std::to_string(stats.bytes) + " bytes in " + std::to_string(stats.entries) +
                           " entries; " + std::to_string(requests) + " requests counted (" +
                           std::to_string(before.hits + before.misses) + " before the threads)",
                       "at most 100 bytes in at most 2 entries; 1800 requests counted");
        }
      }
    }
    // The caller's size limit is applied to the inventory byte count before
    // any allocation: 40 bytes admits the grid arrays (32 and 24 bytes) but
    // no 48-byte cell array; 16 bytes does not even admit the grid.
    ReaderOptions tiny;
    tiny.max_array_bytes = 40;
    Result<Series> d = Series::Open(dir, identity, kSeriesSchema, tiny);
    if (check.Accepted("limits.open_with_40_byte_array_limit", d)) {
      Result<Window> wd = d.value().Cover(0.0, 20.0, Uses());
      check.Refused("limits.array_larger_than_reader_limit", wd.value().Read(1, "mass"), Code::unsupported,
                    {"max_array_bytes", "epochs/0000000001/mass.bin"});
    }
    tiny.max_array_bytes = 16;
    check.Refused("limits.grid_larger_than_reader_limit", Series::Open(dir, identity, kSeriesSchema, tiny),
                  Code::unsupported, {"max_array_bytes", "grid/r_face_m.bin"});
  }

  // =========================================================================
  // Determinism of the container
  // =========================================================================
  {
    const std::string second = scratch + "/series-again";
    const Result<std::string> again = WriteFixture(second, spec);
    check.True("determinism.same_input_same_archive",
               again.ok() && again.value() == identity && TreeDigest(second) == TreeDigest(dir),
               "identical identity and byte-identical tree");
    RemoveTree(second);
    WriterOptions claim;
    claim.publish = PublishMethod::mkdir_claim;
    const std::string third = scratch + "/series-claim";
    const Result<std::string> claimed = WriteFixture(third, spec, claim);
    check.True("determinism.fallback_publish_same_archive",
               claimed.ok() && claimed.value() == identity && TreeDigest(third) == TreeDigest(dir),
               "the documented fallback publish yields the same bytes");
    RemoveTree(third);
    FixtureSpec other = spec;
    other.key = spec.key + 1;
    const std::string fourth = scratch + "/series-other-key";
    const Result<std::string> different = WriteFixture(fourth, other);
    check.True("determinism.other_content_other_identity", different.ok() && different.value() != identity,
               "a different fixture key gives a different identity");
    RemoveTree(fourth);
  }

  // =========================================================================
  // The generic sealed-bundle layer with a second schema name (C5: the
  // restart payload uses the same codec with its own schema and identity)
  // =========================================================================
  {
    const std::string bundle_dir = scratch + "/checkpoint";
    const std::vector<double> state = {1.5, -2.25, 3.0e300, 4.9406564584124654e-324};
    const std::vector<std::uint64_t> counters = {0, 1, 18446744073709551615ull};
    Result<BundleWriter> writer = BundleWriter::Create(bundle_dir, "amhd-checkpoint-1", "checkpoint.txt");
    if (check.Accepted("bundle.create_second_schema", writer)) {
      check.Accepted("bundle.add_array", writer.value().AddArray("state/u.bin", ArrayRef::F64("u", {2, 2}, "J", state)));
      check.Accepted("bundle.add_u64_array",
                     writer.value().AddArray("state/counters.bin", ArrayRef::U64("counters", {3}, "1", counters)));
      Metadata note;
      check.Accepted("bundle.note_fields", note.SetU64("stage", 2));
      check.Accepted("bundle.add_metadata", writer.value().AddMetadata("state/stage.txt", note));
      check.Accepted("bundle.add_table", writer.value().AddText("ledger.tsv", Kind::table, "a\tb\n1\t2\n"));
      Metadata fields;
      check.Accepted("bundle.root_fields", fields.SetU64("generation", 5));
      Result<std::string> published = writer.value().Publish(fields);
      if (check.Accepted("bundle.publish", published)) {
        check.Equal("bundle.root_text", ReadFile(bundle_dir + "/checkpoint.txt"),
                    "generation=5\nindex_digest=" + Sha256Hex(ReadFile(bundle_dir + "/index.tsv")) +
                        "\nschema=amhd-checkpoint-1\n");
        check.Equal("bundle.identity_is_root_hash", published.value(), Sha256Hex(ReadFile(bundle_dir + "/checkpoint.txt")));
        check.Equal("bundle.seal", ReadFile(bundle_dir + "/SEALED"), published.value() + "\n");
        Result<Bundle> bundle = Bundle::Open(bundle_dir, "checkpoint.txt", published.value(), "amhd-checkpoint-1");
        if (check.Accepted("bundle.open_second_schema", bundle)) {
          Result<ArrayPtr> u = bundle.value().ReadArray("state/u.bin");
          check.True("bundle.array_bit_for_bit",
                     u.ok() && u.value()->f64() != nullptr && SameBits(*u.value()->f64(), state) &&
                         u.value()->unit() == "J" && u.value()->shape() == std::vector<std::uint64_t>({2, 2}),
                     "f64 2x2 array identical, unit J");
          Result<ArrayPtr> n = bundle.value().ReadArray("state/counters.bin");
          check.True("bundle.u64_array", n.ok() && n.value()->u64() != nullptr && *n.value()->u64() == counters,
                     "u64 array identical including 2^64-1");
          Result<Metadata> stage = bundle.value().ReadMetadata("state/stage.txt");
          check.True("bundle.metadata_record", stage.ok() && stage.value().GetU64("stage").ok() &&
                                                   stage.value().GetU64("stage").value() == 2,
                     "stage=2");
          check.True("bundle.root_field", bundle.value().root().GetU64("generation").ok() &&
                                              bundle.value().root().GetU64("generation").value() == 5 &&
                                              bundle.value().schema() == "amhd-checkpoint-1",
                     "generation=5, schema amhd-checkpoint-1");
          check.Refused("bundle.read_missing_record", bundle.value().ReadArray("state/none.bin"),
                        Code::missing_coverage, {"state/none.bin"});
          check.Refused("bundle.read_text_as_array", bundle.value().ReadArray("ledger.tsv"), Code::invalid_input,
                        {"not an array"});
        }
        check.Refused("bundle.wrong_schema_required",
                      Bundle::Open(bundle_dir, "checkpoint.txt", published.value(), "amhd-series-1"),
                      Code::unsupported, {"amhd-checkpoint-1"});
        check.Refused("bundle.series_reader_refuses_checkpoint",
                      Series::Open(bundle_dir, published.value(), kSeriesSchema), Code::corrupt, {"series.txt"});
        check.Refused("bundle.wrong_digest",
                      Bundle::Open(bundle_dir, "checkpoint.txt", identity, "amhd-checkpoint-1"),
                      Code::generation_conflict, {"expected digest"});
        check.Refused("bundle.series_as_checkpoint", Bundle::Open(dir, "checkpoint.txt", identity, "amhd-checkpoint-1"),
                      Code::corrupt, {"checkpoint.txt"});
      }
    }
    RemoveTree(bundle_dir);
  }

  RemoveTree(scratch);
  return check.Finish("amhd-test-archive-roundtrip");
}
