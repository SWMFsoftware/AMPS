// tests/make_fixture.cpp -- amhd-archive-make-fixture
//
// Writes the deterministic keyed fixture series (fixture_values.hpp) through
// the production writer and prints the archive identity on standard output
// (one line: 64 lowercase hex characters).  It is the writer side of tests
// whose reading side must not link the writer (test_reader_only.cpp).
//
//   amhd-archive-make-fixture --output <new directory> [--run-id <id>]
//                             [--key <decimal>] [--break-flux-cut <ordinal>]
//
// Exit status: 0 published, 1 the writer refused, 2 usage error.
#include <cstdio>
#include <cstdlib>
#include <string>

#include "fixture_writer.hpp"

int main(int argc, char** argv) {
  using namespace amhd_archive_test;
  FixtureSpec spec;
  std::string output;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (i + 1 >= argc) {
      std::fprintf(stderr, "amhd-archive-make-fixture: option %s needs a value\n", arg.c_str());
      return 2;
    }
    const std::string value = argv[++i];
    if (arg == "--output") {
      output = value;
    } else if (arg == "--run-id") {
      spec.run_id = value;
    } else if (arg == "--key") {
      spec.key = std::strtoull(value.c_str(), nullptr, 10);
    } else if (arg == "--break-flux-cut") {
      spec.break_flux_cut = std::strtoll(value.c_str(), nullptr, 10);
      spec.break_flux_Wb = 0.5;
    } else {
      std::fprintf(stderr, "amhd-archive-make-fixture: unknown option %s\n", arg.c_str());
      return 2;
    }
  }
  if (output.empty()) {
    std::fprintf(stderr, "usage: amhd-archive-make-fixture --output <new directory> [--run-id <id>] "
                         "[--key <decimal>] [--break-flux-cut <ordinal>]\n");
    return 2;
  }
  const AMPS::MHD::Result<std::string> identity = WriteFixture(output, spec);
  if (!identity.ok()) {
    std::fprintf(stderr, "amhd-archive-make-fixture: %s\n", identity.error().Describe().c_str());
    return 1;
  }
  std::printf("%s\n", identity.value().c_str());
  return 0;
}
