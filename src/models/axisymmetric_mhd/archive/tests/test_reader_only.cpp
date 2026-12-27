// tests/test_reader_only.cpp -- the link-level dependency rule of proposal
// 3.1 ("The reader never links solver or writer"; E3 "run a clean reader-only
// build").
//
//   amhd-test-archive-reader-only --scratch <directory>
//                                 --fixture-tool <amhd-archive-make-fixture>
//
// This program is linked against the reader library ONLY (see CMakeLists:
// target_link_libraries(... amhd_reader)).  It includes no writer header.
// That it builds and runs proves that the reader needs no writer symbol;
// the nm check (cmake/CheckReaderIndependence.cmake) proves it on the
// symbol tables.
//
// The archive is produced by a separate process, amhd-archive-make-fixture
// (the writer side), whose identity line is the only thing passed over.
// The expected values are regenerated here from the fixture key
// (fixture_values.hpp, which depends on the C++ standard library only).
#include <cstdint>
#include <string>
#include <vector>

#include "amps_mhd/reader.hpp"
#include "fixture_values.hpp"
#include "test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::Archive;
using namespace amhd_archive_test;

int main(int argc, char** argv) {
  const char* const program = "amhd-test-archive-reader-only";
  std::vector<std::string> args;
  if (!ParseArgs(argc, argv, {"--scratch", "--fixture-tool"}, &args)) return 2;
  const std::string scratch = args[0], tool = args[1];
  if (!FreshDirectory(scratch)) {
    std::fprintf(stderr, "cannot create the scratch directory %s\n", scratch.c_str());
    return 2;
  }
  Checker check;
  const FixtureSpec spec;
  const std::string dir = scratch + "/series";

  // The writer runs in another process.
  const ProgramResult made = RunProgram({tool, "--output", dir});
  check.Equal("fixture_tool.exit_status", std::to_string(made.status), "0");
  const std::string identity = made.out.size() == 65 ? made.out.substr(0, 64) : std::string();
  check.True("fixture_tool.prints_identity_line", made.out.size() == 65 && made.out[64] == '\n' && IsDigestHex(identity),
             "64 lowercase hex characters and a newline");
  check.Equal("fixture_tool.identity_is_sha256_of_series_txt", identity, Sha256Hex(ReadFile(dir + "/series.txt")));
  if (identity.empty()) {
    std::printf("fixture tool stderr: %s\n", made.err.c_str());
    return check.Finish(program);
  }
  // A second run onto the same directory must be refused by the writer and
  // leave the archive as it is.
  const std::string tree = TreeDigest(dir);
  const ProgramResult again = RunProgram({tool, "--output", dir});
  check.True("fixture_tool.refuses_existing_target", again.status == 1 && again.out.empty() && TreeDigest(dir) == tree,
             "exit 1, nothing printed, archive byte-identical");

  // Reader-only access.
  Result<Series> opened = Series::Open(dir, identity, kSeriesSchema);
  if (!check.Accepted("reader_only.open", opened)) return check.Finish(program);
  const Series& series = opened.value();
  check.True("reader_only.series_info", series.info().run_id == "fixture-a" && series.info().nr == 3 &&
                                            series.info().ntheta == 2 && series.cut_count() == 3,
             "run fixture-a, 3 x 2 cells, 3 cuts");
  Result<Window> window = series.Cover(0.0, 20.0, Uses());
  if (check.Accepted("reader_only.cover", window)) {
    std::size_t identical = 0, total = 0;
    for (std::uint64_t c = 0; c < spec.cuts(); ++c) {
      for (const std::string& name : FixtureF64Names(spec, c)) {
        ++total;
        Result<ArrayPtr> array = window.value().Read(c, name);
        const std::vector<double> expected = FixtureF64(spec, c, name);
        bool same = array.ok() && array.value()->f64() != nullptr && array.value()->f64()->size() == expected.size();
        for (std::size_t k = 0; same && k < expected.size(); ++k) {
          same = Bits((*array.value()->f64())[k]) == Bits(expected[k]);
        }
        if (same) ++identical;
      }
      for (const char* name : {"region", "valid"}) {
        ++total;
        Result<ArrayPtr> array = window.value().Read(c, name);
        if (array.ok() && array.value()->u8() != nullptr && *array.value()->u8() == FixtureU8(spec, c, name)) ++identical;
      }
      ++total;
      Result<ArrayPtr> flags = window.value().Read(c, "flags");
      if (flags.ok() && flags.value()->u32() != nullptr && *flags.value()->u32() == FixtureU32(spec, c, "flags")) {
        ++identical;
      }
      Result<TextPtr> ledger = window.value().Ledger(c);
      ++total;
      if (ledger.ok() && *ledger.value() == FixtureLedger(spec, c)) ++identical;
    }
    // 12 + 7 caches twice, plus one ledger per cut: 19 + 12 + 19 + 3 = 53.
    check.Equal("reader_only.all_records_bit_for_bit", std::to_string(identical) + " of " + std::to_string(total),
                "53 of 53");
    Result<FluxImbalance> flux = window.value().MeasureFluxImbalance(1);
    check.True("reader_only.flux_imbalance", flux.ok() && flux.value().max_relative == 0.0, "exactly balanced");
  }
  Result<VerifyReport> report = series.VerifyAll(VerifyOptions());
  check.True("reader_only.verify_all", report.ok() && report.value().records == 61, "61 records verified");
  check.True("reader_only.geometry", series.geometry().volume_m3.size() == 6 && series.geometry().volume_m3[0] > 0.0,
             "geometry recomputed");
  check.Refused("reader_only.wrong_digest", Series::Open(dir, std::string(64, '0'), kSeriesSchema),
                Code::generation_conflict, {"expected digest"});
  check.Equal("reader_only.archive_untouched", TreeDigest(dir), tree);

  RemoveTree(scratch);
  return check.Finish(program);
}
