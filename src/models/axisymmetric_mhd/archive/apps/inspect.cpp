// apps/inspect.cpp -- amhd-inspect: standalone inspection of a sealed
// `amhd-series-1` archive (proposal v3, Appendix C, E2: "Inspection must
// return a nonzero code on missing or invalid required data").
//
// Links the read-only reader ONLY (proposal 3.1).  It never writes into the
// archive: the only file it creates is the report, which is refused if it
// would lie inside the archive directory or already exists.
//
// Usage
//   amhd-inspect --series <dir>/series.txt --print-identity
//       Print the identity of <dir> (64 lowercase hex characters and a
//       newline) so that the digest can be recorded out of band.  Nothing
//       but the identity is written to standard output, and it is written
//       only after the WHOLE archive has been verified under its own seal
//       (every record hash-checked, as in --verify-all without a flux gate):
//       the moment a digest is recorded is the moment the archive must be
//       known to be intact.
//
//   amhd-inspect --series <dir>/series.txt --expected-digest <hex> --verify-all
//                [--report <file.json>] [--max-flux-imbalance <number>]
//       Open the series against the out-of-band identity, then hash-check
//       every record of every cut, re-validate every text record, decode and
//       content-check every array, recompute the geometry and measure the
//       magnetic flux imbalance of every cell of every cut.  With
//       --max-flux-imbalance the measured maximum (relative, dimensionless,
//       see reader.hpp) is gated against the caller's number; without it the
//       value is reported and the report says that no gate was applied.
//
//   amhd-inspect --series <dir>/series.txt --expected-digest <hex> --replay-ledger
//                [--report <file.json>] [--max-ledger-closure <number>]
//       The independent replay of the conservation ledger, from the archive
//       alone (replay_ledger.hpp has the whole contract).  Open the series
//       against the out-of-band identity, read every ledger.tsv as table
//       revision `amhd-ledger-1`, sum the stored cell arrays (mass, pr,
//       ptheta, lz, etot, flux_phi and every tag mass; compensated summation;
//       all cells and, when the ledger has sector rows, the cells whose
//       angular index is below `run_sector_cells` of config.txt) and check,
//       for every interval between two consecutive cuts and every ledger and
//       region present, that the change of the sum equals the booked
//       transfers:
//         closure = |S_k - S_{k-1} - T|
//                   / (A_k + A_{k-1} + sum of |each transfer term|)
//       (dimensionless; S sum, A sum of absolute values, T the inflows or
//       the sector boundary term plus source and equilibrium).  The booked
//       start and finish inventories are compared with the sums as well.
//       With --max-ledger-closure the largest closure is gated against the
//       caller's number; without it the value is reported and the report
//       says that no gate was applied.  A malformed or incomplete table is a
//       failure that names the cut.  Only the records the replay needs are
//       read (and hash-checked): this mode does not replace --verify-all.
//       At most one decoded array is held at a time.
//
// The expected digest is REQUIRED for --verify-all and --replay-ledger (C1:
// "Explicitly supply the expected identity out of band"): an archive that
// only agrees with itself proves nothing about which run it is.  Exactly one
// of the three modes must be given, and each gate option belongs to its mode.
//
// Exit status
//   0  everything requested was verified
//   1  missing or invalid data, or a gate that was applied and not met (the
//      report, if requested, is still written and carries the error; after
//      a failed --max-ledger-closure gate it carries the measured values
//      too)
//   2  usage error, or the report could not be written
//
// Report (JSON, one object).  Common members: tool, mode, series,
// expected_digest, status (PASS or FAIL), error (null or
// code/operation/detail), identity, schema, run_id, cuts, grid,
// not_evaluated[].  `not_evaluated` lists what this tool does NOT check, so
// that a PASS is never read as more than it is.
//   mode verify-all adds: records_verified, bytes_verified, flux_imbalance,
//     cut_reports[].
//   mode replay-ledger adds: ledger_revision, sector, intervals_replayed,
//     closures_evaluated, arrays_summed, bytes_summed, ledger_closure (gate,
//     limit), max_closure (value, ledger, region, quantity, cut,
//     signed_residual, scale), max_inventory_disagreement (value, ledger,
//     region, quantity, cut, term, array_cut, booked, summed, scale),
//     closures[] (per ledger, region and quantity: array, blocks, intervals,
//     max_closure, cut, max_inventory_disagreement, inventory_cut),
//     rows (total, replayed, sector) and rows_not_replayed (heating,
//     magnetic_flux_imbalance).
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <climits>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <locale>
#include <sstream>
#include <string>
#include <vector>

#include "amps_mhd/reader.hpp"
#include "amps_mhd/sha256.hpp"
#include "replay_ledger.hpp"

namespace {

using namespace AMPS::MHD;
using namespace AMPS::MHD::Archive;

const char* const kUsage =
    "usage:\n"
    "  amhd-inspect --series <dir>/series.txt --print-identity\n"
    "  amhd-inspect --series <dir>/series.txt --expected-digest <hex> --verify-all\n"
    "               [--report <file.json>] [--max-flux-imbalance <number>]\n"
    "  amhd-inspect --series <dir>/series.txt --expected-digest <hex> --replay-ledger\n"
    "               [--report <file.json>] [--max-ledger-closure <number>]\n";

int Usage(const std::string& problem) {
  std::fprintf(stderr, "amhd-inspect: %s\n%s", problem.c_str(), kUsage);
  return 2;
}

// JSON string literal (RFC 8259 escaping).
std::string Json(const std::string& text) {
  std::string out = "\"";
  for (unsigned char c : text) {
    if (c == '"' || c == '\\') {
      out.push_back('\\');
      out.push_back(static_cast<char>(c));
    } else if (c < 0x20) {
      char buf[8];
      std::snprintf(buf, sizeof buf, "\\u%04x", static_cast<unsigned>(c));
      out += buf;
    } else {
      out.push_back(static_cast<char>(c));
    }
  }
  out.push_back('"');
  return out;
}

// JSON number of a finite double (the codec's canonical text is valid JSON).
std::string JsonNumber(double value) {
  Result<std::string> text = FormatF64(value);
  return text.ok() ? text.value() : std::string("null");
}

std::string JsonFlux(const FluxImbalance& flux) {
  return "{\"max_relative\": " + JsonNumber(flux.max_relative) + ", \"cut\": " + FormatU64(flux.ordinal) +
         ", \"i\": " + FormatU64(flux.i) + ", \"j\": " + FormatU64(flux.j) + ", \"signed_sum_Wb\": " +
         JsonNumber(flux.signed_sum_Wb) + ", \"scale_Wb\": " + JsonNumber(flux.scale_Wb) + "}";
}

// realpath of an existing path; empty on failure.
std::string RealPath(const std::string& path) {
  char buffer[PATH_MAX];
  return ::realpath(path.c_str(), buffer) == nullptr ? std::string() : std::string(buffer);
}

std::string ParentOf(const std::string& path) {
  const std::size_t slash = path.rfind('/');
  if (slash == std::string::npos) return ".";
  return slash == 0 ? "/" : path.substr(0, slash);
}

// Create the report as a NEW file (never overwrite an earlier result).
bool WriteNewFile(const std::string& path, const std::string& bytes, std::string* problem) {
  const int fd = ::open(path.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0666);
  if (fd < 0) {
    *problem = "cannot create the report '" + path + "' (it must not exist yet)";
    return false;
  }
  std::size_t done = 0;
  while (done < bytes.size()) {
    const ssize_t put = ::write(fd, bytes.data() + done, bytes.size() - done);
    if (put <= 0) {
      ::close(fd);
      *problem = "cannot write the report '" + path + "'";
      return false;
    }
    done += static_cast<std::size_t>(put);
  }
  if (::close(fd) != 0) {
    *problem = "cannot close the report '" + path + "'";
    return false;
  }
  return true;
}

struct Options {
  std::string series;           // <dir>/series.txt
  std::string expected_digest;
  std::string report;
  bool print_identity = false;
  bool verify_all = false;
  bool replay_ledger = false;
  bool have_limit = false;          // --max-flux-imbalance given (mode --verify-all)
  double limit = 0.0;               // its value, dimensionless
  bool have_closure_limit = false;  // --max-ledger-closure given (mode --replay-ledger)
  double closure_limit = 0.0;       // its value, dimensionless
};

// Value of a gate option: any finite non-negative decimal number, parsed in
// the classic locale.  False for anything else (sign, nan, inf, trailing
// text, a value above 1e300).
bool ParseLimit(const std::string& text, double* out) {
  std::istringstream in(text);
  in.imbue(std::locale::classic());
  in >> *out;
  return !(in.fail() || in.peek() != std::istringstream::traits_type::eof() || !(*out >= 0.0) ||
           *out > 1.0e300);
}

// The members every report starts with: tool, mode, series, expected_digest,
// status and error.  The caller appends its own members and closes the object.
std::string ReportHead(const char* mode, const Options& options, bool pass, const Error& error) {
  std::string json = std::string("{\n  \"tool\": \"amhd-inspect\",\n  \"mode\": ") + Json(mode);
  json += ",\n  \"series\": " + Json(options.series);
  json += ",\n  \"expected_digest\": " + Json(options.expected_digest);
  json += std::string(",\n  \"status\": ") + (pass ? "\"PASS\"" : "\"FAIL\"");
  if (pass) {
    json += ",\n  \"error\": null";
  } else {
    json += ",\n  \"error\": {\"code\": " + Json(CodeName(error.code)) + ", \"operation\": " +
            Json(error.operation) + ", \"detail\": " + Json(error.detail) + "}";
  }
  return json;
}

// ---------------------------------------------------------------------------
// --replay-ledger
// ---------------------------------------------------------------------------
// Largest closure of the replay as a JSON object; every member is null when
// the series has no interval.
std::string JsonClosure(const amhd_inspect::ClosureRecord& c) {
  if (!c.evaluated) {
    return "{\"value\": null, \"ledger\": null, \"region\": null, \"quantity\": null, \"cut\": null, "
           "\"signed_residual\": null, \"scale\": null}";
  }
  return "{\"value\": " + JsonNumber(c.value) + ", \"ledger\": " + Json(c.ledger) + ", \"region\": " +
         Json(c.region) + ", \"quantity\": " + Json(c.quantity) + ", \"cut\": " + FormatU64(c.cut) +
         ", \"signed_residual\": " + JsonNumber(c.signed_residual) + ", \"scale\": " + JsonNumber(c.scale) + "}";
}

// Largest inventory disagreement of the replay as a JSON object.
std::string JsonInventory(const amhd_inspect::InventoryRecord& d) {
  if (!d.evaluated) {
    return "{\"value\": null, \"ledger\": null, \"region\": null, \"quantity\": null, \"cut\": null, "
           "\"term\": null, \"array_cut\": null, \"booked\": null, \"summed\": null, \"scale\": null}";
  }
  return "{\"value\": " + JsonNumber(d.value) + ", \"ledger\": " + Json(d.ledger) + ", \"region\": " +
         Json(d.region) + ", \"quantity\": " + Json(d.quantity) + ", \"cut\": " + FormatU64(d.cut) +
         ", \"term\": " + Json(d.term) + ", \"array_cut\": " + FormatU64(d.array_cut) + ", \"booked\": " +
         JsonNumber(d.booked) + ", \"summed\": " + JsonNumber(d.summed) + ", \"scale\": " +
         JsonNumber(d.scale) + "}";
}

// A dimensionless number for the summary lines on standard output (the
// report holds the exact value).
std::string Scientific(double value) {
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.3e", value);
  return buf;
}

// Everything of mode --replay-ledger after the options were checked.
// Returns the exit status of the program (0, 1 or 2, see the header comment).
int RunReplayLedger(const Options& options, const std::string& directory) {
  // The replay needs two sums of each array and nothing else, so the reader
  // keeps no array: memory stays at one decoded array however many cuts the
  // archive has.
  ReaderOptions reader;
  reader.cache_bytes = 0;

  std::string body;  // members after the common head
  bool pass = false;
  bool replayed = false;
  Error error;
  amhd_inspect::ReplayReport replay;
  Result<Series> series = Series::Open(directory, options.expected_digest, kSeriesSchema, reader);
  if (!series.ok()) {
    error = series.error();
  } else {
    const Series& s = series.value();
    const SeriesInfo& info = s.info();
    body += ",\n  \"identity\": " + Json(s.identity());
    body += ",\n  \"schema\": " + Json(info.schema);
    body += ",\n  \"run_id\": " + Json(info.run_id);
    body += ",\n  \"cuts\": " + FormatU64(info.cuts);
    body += ",\n  \"grid\": {\"nr\": " + FormatU64(info.nr) + ", \"ntheta\": " + FormatU64(info.ntheta) +
            ", \"digest\": " + Json(s.grid_digest()) + "}";
    Result<amhd_inspect::ReplayReport> result = amhd_inspect::ReplayLedger(s);
    if (!result.ok()) {
      error = result.error();
    } else {
      replayed = true;
      replay = result.value();
      const amhd_inspect::ClosureRecord& worst = replay.max_closure;

      // --- the gate: the caller's limit on the largest closure ----------------
      pass = true;
      if (options.have_closure_limit) {
        const std::string requested = "largest ledger closure of '" + directory + "' within the caller's limit " +
                                      JsonNumber(options.closure_limit);
        Where where;
        if (!worst.evaluated) {
          // A gate that cannot be evaluated is not met: nothing was closed.
          pass = false;
          error = MakeArchiveError(Code::missing_coverage, "amhd-inspect::GateLedgerClosure", requested,
                                   "the series has one cut and therefore no interval: there is no closure "
                                   "to gate",
                                   where);
        } else if (worst.value > options.closure_limit) {
          pass = false;
          where.file = CutRecordPath(worst.cut, "ledger.tsv");
          where.record = "ledger " + worst.ledger + ", region " + worst.region + ", quantity " + worst.quantity;
          where.cut = static_cast<std::int64_t>(worst.cut);
          error = MakeArchiveError(Code::nonphysical, "amhd-inspect::GateLedgerClosure", requested,
                                   "ledger closure " + JsonNumber(worst.value) + " of the interval from cut " +
                                       FormatU64(worst.cut - 1) + " to cut " + FormatU64(worst.cut) +
                                       " exceeds the limit " + JsonNumber(options.closure_limit) +
                                       " (signed residual " + JsonNumber(worst.signed_residual) + ", scale " +
                                       JsonNumber(worst.scale) + ", in the unit of the quantity)",
                                   where);
        }
      }

      // --- the measured values (also after a failed gate) ---------------------
      body += ",\n  \"ledger_revision\": " + Json(amhd_inspect::kLedgerRevision);
      body += ",\n  \"sector\": {\"run_sector_cells\": " +
              (replay.sector_defined ? FormatU64(replay.sector_angular_cells) : std::string("null")) +
              ", \"cells\": " +
              (replay.sector_defined ? FormatU64(replay.sector_angular_cells * info.nr) : std::string("null")) +
              "}";
      body += ",\n  \"intervals_replayed\": " + FormatU64(replay.intervals);
      body += ",\n  \"closures_evaluated\": " + FormatU64(replay.closures);
      body += ",\n  \"arrays_summed\": " + FormatU64(replay.arrays_summed);
      body += ",\n  \"bytes_summed\": " + FormatU64(replay.bytes_summed);
      body += ",\n  \"ledger_closure\": {\"gate\": " +
              std::string(options.have_closure_limit ? "\"applied\"" : "\"not_applied\"") + ", \"limit\": " +
              (options.have_closure_limit ? JsonNumber(options.closure_limit) : std::string("null")) + "}";
      body += ",\n  \"max_closure\": " + JsonClosure(worst);
      body += ",\n  \"max_inventory_disagreement\": " + JsonInventory(replay.max_inventory_disagreement);
      body += ",\n  \"closures\": [";
      for (std::size_t n = 0; n < replay.series.size(); ++n) {
        const amhd_inspect::ReplaySeries& e = replay.series[n];
        body += std::string(n == 0 ? "" : ",") + "\n    {\"ledger\": " + Json(e.ledger) + ", \"region\": " +
                Json(e.region) + ", \"quantity\": " + Json(e.quantity) + ", \"array\": " + Json(e.array) +
                ", \"blocks\": " + FormatU64(e.blocks) + ", \"intervals\": " + FormatU64(e.intervals) +
                ", \"max_closure\": " + (e.intervals > 0 ? JsonNumber(e.max_closure) : std::string("null")) +
                ", \"cut\": " + (e.intervals > 0 ? FormatU64(e.max_closure_cut) : std::string("null")) +
                ", \"max_inventory_disagreement\": " + JsonNumber(e.max_inventory_disagreement) +
                ", \"inventory_cut\": " + FormatU64(e.max_inventory_cut) + "}";
      }
      body += "\n  ]";
      body += ",\n  \"rows\": {\"total\": " + FormatU64(replay.rows) + ", \"replayed\": " +
              FormatU64(replay.rows_replayed) + ", \"sector\": " + FormatU64(replay.rows_sector) + "}";
      body += ",\n  \"rows_not_replayed\": {\"heating\": " + FormatU64(replay.rows_heating) +
              ", \"magnetic_flux_imbalance\": " + FormatU64(replay.rows_magnetic_flux_imbalance) + "}";
    }
  }

  std::string json = ReportHead("replay-ledger", options, pass, error);
  json += body;
  // What a PASS of this mode does not cover.
  json += ",\n  \"not_evaluated\": [";
  if (!options.have_closure_limit) {
    json += "\"ledger closure gate (no --max-ledger-closure given; the value is reported only)\", ";
  }
  json += "\"rows of quantity heating and magnetic_flux_imbalance (counted only)\", "
          "\"terms residual, cumulative_residual and cumulative_scale (required and parsed, not compared)\", "
          "\"column unit (not interpreted)\", "
          "\"records the replay does not read (flux_r, flux_theta, region, valid, flags, derived caches, "
          "tracks tables) are not hash-checked by this mode: see --verify-all\"]";
  json += "\n}\n";

  if (!options.report.empty()) {
    std::string problem;
    if (!WriteNewFile(options.report, json, &problem)) {
      std::fprintf(stderr, "amhd-inspect: %s\n", problem.c_str());
      return 2;
    }
  }
  if (replayed) {
    const amhd_inspect::ClosureRecord& c = replay.max_closure;
    const amhd_inspect::InventoryRecord& d = replay.max_inventory_disagreement;
    std::printf("amhd-inspect: replay-ledger cuts %s, intervals %s, closures %s, arrays summed %s\n",
                FormatU64(replay.cuts).c_str(), FormatU64(replay.intervals).c_str(),
                FormatU64(replay.closures).c_str(), FormatU64(replay.arrays_summed).c_str());
    if (c.evaluated) {
      const std::string gate =
          options.have_closure_limit ? "limit " + Scientific(options.closure_limit) : std::string("not applied");
      std::printf("amhd-inspect: max closure %s (ledger %s, region %s, quantity %s, cut %s), gate %s\n",
                  Scientific(c.value).c_str(), c.ledger.c_str(), c.region.c_str(), c.quantity.c_str(),
                  FormatU64(c.cut).c_str(), gate.c_str());
    } else {
      std::printf("amhd-inspect: max closure not evaluated (one cut, no interval)\n");
    }
    if (d.evaluated) {
      std::printf("amhd-inspect: max inventory disagreement %s (ledger %s, region %s, quantity %s, term %s, "
                  "cut %s)\n",
                  Scientific(d.value).c_str(), d.ledger.c_str(), d.region.c_str(), d.quantity.c_str(),
                  d.term.c_str(), FormatU64(d.cut).c_str());
    }
    std::printf("amhd-inspect: rows counted but not replayed: heating %s, magnetic_flux_imbalance %s\n",
                FormatU64(replay.rows_heating).c_str(), FormatU64(replay.rows_magnetic_flux_imbalance).c_str());
  }
  if (pass) {
    std::printf("amhd-inspect: PASS %s identity %s\n", options.series.c_str(), options.expected_digest.c_str());
    return 0;
  }
  std::fprintf(stderr, "amhd-inspect: FAIL %s\n", error.Describe().c_str());
  return 1;
}

}  // namespace

int main(int argc, char** argv) {
  Options options;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    const auto value = [&](std::string* out) {
      if (i + 1 >= argc) return false;
      *out = argv[++i];
      return true;
    };
    if (arg == "--series") {
      if (!options.series.empty() || !value(&options.series)) return Usage("--series needs one value");
    } else if (arg == "--expected-digest") {
      if (!options.expected_digest.empty() || !value(&options.expected_digest)) {
        return Usage("--expected-digest needs one value");
      }
    } else if (arg == "--report") {
      if (!options.report.empty() || !value(&options.report)) return Usage("--report needs one value");
    } else if (arg == "--max-flux-imbalance") {
      std::string text;
      if (options.have_limit || !value(&text)) return Usage("--max-flux-imbalance needs one value");
      if (!ParseLimit(text, &options.limit)) return Usage("--max-flux-imbalance must be a finite number >= 0");
      options.have_limit = true;
    } else if (arg == "--max-ledger-closure") {
      std::string text;
      if (options.have_closure_limit || !value(&text)) return Usage("--max-ledger-closure needs one value");
      if (!ParseLimit(text, &options.closure_limit)) {
        return Usage("--max-ledger-closure must be a finite number >= 0");
      }
      options.have_closure_limit = true;
    } else if (arg == "--print-identity") {
      options.print_identity = true;
    } else if (arg == "--verify-all") {
      options.verify_all = true;
    } else if (arg == "--replay-ledger") {
      options.replay_ledger = true;
    } else {
      return Usage("unknown option '" + arg + "'");
    }
  }
  if (options.series.empty()) return Usage("--series <dir>/series.txt is required");
  if ((options.print_identity ? 1 : 0) + (options.verify_all ? 1 : 0) + (options.replay_ledger ? 1 : 0) != 1) {
    return Usage("exactly one of --print-identity, --verify-all and --replay-ledger is required");
  }
  // The series is named by its root metadata file, as in the proposal's
  // commands (E2, D2 `series = plasma/series.txt`).
  const std::string root_name = std::string("/") + kSeriesRootName;
  if (options.series.size() <= root_name.size() ||
      options.series.compare(options.series.size() - root_name.size(), root_name.size(), root_name) != 0) {
    return Usage("--series must name the file <dir>/series.txt");
  }
  const std::string directory = options.series.substr(0, options.series.size() - root_name.size());

  // ------------------------------------------------------------------------
  // --print-identity
  // ------------------------------------------------------------------------
  if (options.print_identity) {
    if (!options.expected_digest.empty() || !options.report.empty() || options.have_limit ||
        options.have_closure_limit) {
      return Usage("--print-identity takes no other option than --series");
    }
    std::ifstream in(options.series, std::ios::binary);
    std::ostringstream bytes;
    bytes << in.rdbuf();
    if (!in) {
      std::fprintf(stderr, "amhd-inspect: cannot read '%s'\n", options.series.c_str());
      return 1;
    }
    // The identity is the SHA-256 of the exact series.txt bytes (C1).  It is
    // printed only if the reader accepts the whole archive under it and
    // every record verifies, so the digest of a damaged or unsealed
    // directory can never be recorded.
    const std::string identity = Sha256Hex(bytes.str());
    Result<Series> series = Series::Open(directory, identity, kSeriesSchema);
    if (!series.ok()) {
      std::fprintf(stderr, "amhd-inspect: %s\n", series.error().Describe().c_str());
      return 1;
    }
    Result<VerifyReport> verified = series.value().VerifyAll(VerifyOptions());
    if (!verified.ok()) {
      std::fprintf(stderr, "amhd-inspect: %s\n", verified.error().Describe().c_str());
      return 1;
    }
    std::printf("%s\n", series.value().identity().c_str());
    return 0;
  }

  // ------------------------------------------------------------------------
  // --verify-all and --replay-ledger: what the two modes share
  // ------------------------------------------------------------------------
  if (options.expected_digest.empty()) {
    return Usage(std::string(options.verify_all ? "--verify-all" : "--replay-ledger") +
                 " requires --expected-digest <hex> (the identity recorded out of band; "
                 "see --print-identity)");
  }
  // Each gate belongs to the mode that measures its quantity.
  if (options.verify_all && options.have_closure_limit) {
    return Usage("--max-ledger-closure belongs to --replay-ledger, not to --verify-all");
  }
  if (options.replay_ledger && options.have_limit) {
    return Usage("--max-flux-imbalance belongs to --verify-all, not to --replay-ledger");
  }
  if (!options.report.empty()) {
    // The report must not be written into the archive.
    const std::string archive_real = RealPath(directory);
    const std::string report_parent = RealPath(ParentOf(options.report));
    if (report_parent.empty()) return Usage("the directory of --report does not exist");
    if (!archive_real.empty() &&
        (report_parent == archive_real ||
         report_parent.compare(0, archive_real.size() + 1, archive_real + "/") == 0)) {
      return Usage("--report must not lie inside the archive directory");
    }
    struct stat st;
    if (::lstat(options.report.c_str(), &st) == 0) {
      return Usage("the report file already exists; an earlier result is never overwritten");
    }
  }

  if (options.replay_ledger) return RunReplayLedger(options, directory);

  // ------------------------------------------------------------------------
  // --verify-all
  // ------------------------------------------------------------------------
  VerifyOptions verify;
  verify.gate_flux_imbalance = options.have_limit;
  verify.max_flux_imbalance = options.limit;

  std::string body;  // members after the common head
  bool pass = false;
  Error error;
  Result<Series> series = Series::Open(directory, options.expected_digest, kSeriesSchema);
  if (!series.ok()) {
    error = series.error();
  } else {
    const Series& s = series.value();
    const SeriesInfo& info = s.info();
    body += ",\n  \"identity\": " + Json(s.identity());
    body += ",\n  \"schema\": " + Json(info.schema);
    body += ",\n  \"run_id\": " + Json(info.run_id);
    body += ",\n  \"cuts\": " + FormatU64(info.cuts);
    // Geometry recomputed by the reader from the stored face coordinates.
    double volume = 0.0;
    for (double v : s.geometry().volume_m3) volume += v;
    body += ",\n  \"grid\": {\"nr\": " + FormatU64(info.nr) + ", \"ntheta\": " + FormatU64(info.ntheta) +
            ", \"digest\": " + Json(s.grid_digest()) + ", \"recomputed_volume_m3\": " + JsonNumber(volume) + "}";
    Result<VerifyReport> report = s.VerifyAll(verify);
    if (!report.ok()) {
      error = report.error();
    } else {
      pass = true;
      const VerifyReport& r = report.value();
      body += ",\n  \"records_verified\": " + FormatU64(r.records);
      body += ",\n  \"bytes_verified\": " + FormatU64(r.bytes);
      body += ",\n  \"flux_imbalance\": {\"gate\": " +
              std::string(r.flux_gated ? "\"applied\"" : "\"not_applied\"") + ", \"limit\": " +
              (r.flux_gated ? JsonNumber(r.flux_limit) : std::string("null")) + ", \"worst\": " +
              JsonFlux(r.worst_flux) + "}";
      body += ",\n  \"cut_reports\": [";
      for (std::size_t k = 0; k < r.cuts.size(); ++k) {
        const CutVerification& c = r.cuts[k];
        body += std::string(k == 0 ? "" : ",") + "\n    {\"ordinal\": " + FormatU64(c.info.ordinal) +
                ", \"elapsed_s\": " + JsonNumber(c.info.elapsed_s) + ", \"generation\": " +
                FormatU64(c.info.generation) + ", \"accepted_steps\": " + FormatU64(c.info.accepted_steps) +
                ", \"digest\": " + Json(c.digest) + ", \"records\": " + FormatU64(c.records) +
                ", \"bytes\": " + FormatU64(c.bytes) + ", \"stored_max_div_b_residual\": " +
                JsonNumber(c.info.max_div_b_residual) + ", \"flux_imbalance\": " + JsonFlux(c.flux) + "}";
      }
      body += "\n  ]";
    }
  }

  std::string json = ReportHead("verify-all", options, pass, error);
  json += body;
  // What a PASS does not cover (deferred to solver integration, README).
  json += ",\n  \"not_evaluated\": [";
  if (!options.have_limit) {
    json += "\"flux imbalance gate (no --max-flux-imbalance given; the value is reported only)\", ";
  }
  json += "\"derived caches (rho, p, v, B, div_v, heat, div_B) against values recovered from the "
          "conserved arrays\", \"content of ledger.tsv and tracks tables beyond table structure\", "
          "\"field sampling (C4)\"]";
  json += "\n}\n";

  if (!options.report.empty()) {
    std::string problem;
    if (!WriteNewFile(options.report, json, &problem)) {
      std::fprintf(stderr, "amhd-inspect: %s\n", problem.c_str());
      return 2;
    }
  }
  if (pass) {
    std::printf("amhd-inspect: PASS %s identity %s\n", options.series.c_str(), options.expected_digest.c_str());
    return 0;
  }
  std::fprintf(stderr, "amhd-inspect: FAIL %s\n", error.Describe().c_str());
  return 1;
}
