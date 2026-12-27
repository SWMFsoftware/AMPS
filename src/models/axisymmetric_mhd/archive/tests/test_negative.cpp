// tests/test_negative.cpp -- the reader REFUSES every malformed archive, and
// with the right error class (proposal E3 "Reject truncation, tampering,
// altered inventories, links, traversal, overflow, broken epoch chains,
// missing cuts, absent caches, and coverage gaps"; C1; C3; E4).
//
//   amhd-test-archive-negative --scratch <directory>
//
// Method.  A pristine fixture archive is written once.  Every case works on
// a fresh copy and is one of
//   raw     the copy is damaged and opened with the GENUINE identity: the
//           damage must be detected through the hashes (Code::corrupt), or
//           through the tree/inventory comparison;
//   forged  the forbidden content is planted and then EVERY hash, digest and
//           seal is re-derived by the independent forger (forge.hpp), so the
//           archive is internally consistent.  It is opened
//             (1) with the forged identity: the format RULE itself must
//                 refuse it (a hash cannot), and
//             (2) with the genuine identity: Code::generation_conflict,
//                 because it is not the archive that was recorded;
//   valid forgery  a consistent re-sealing that yields a well-formed but
//           different archive (for example a truncated series): only the
//           out-of-band identity can refuse it, and it must.
//
// Error classes (README "Error classes")
//   corrupt              malformed, hash-inconsistent, tree != inventory
//   generation_conflict  well-formed but the wrong identity or lineage
//   unsupported          unknown schema or token
//   invalid_input        not a published archive / bad request
//   missing_coverage     a cut or array needed by a request is not available
//   nonphysical          non-finite or out-of-range physical content
//   io_failure           the operating system refused
// Every refusal must also say what was requested and what is wrong
// ("requested:", "problem:") and, where a record is at fault, name it.
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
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

const char* const kProgram = "amhd-test-archive-negative";

struct Lab {
  Checker check;
  std::string scratch;
  std::string pristine;   // never modified
  std::string identity;   // its genuine identity
  FixtureSpec spec;

  std::string Copy() const {
    const std::string dir = scratch + "/case";
    CopyTree(pristine, dir);
    return dir;
  }
  Result<Series> Open(const std::string& dir, const std::string& id) const {
    return Series::Open(dir, id, kSeriesSchema);
  }
  // A refusal must carry the request and the problem.
  template <class R>
  void Refuse(const std::string& name, const R& result, Code code, std::vector<std::string> needles) {
    needles.push_back("requested:");
    needles.push_back("problem:");
    check.Refused(name, result, code, needles);
  }
  // raw: damaged copy, genuine identity.
  void Raw(const std::string& name, const std::function<void(const std::string&)>& damage, Code code,
           const std::vector<std::string>& needles) {
    const std::string dir = Copy();
    damage(dir);
    Refuse(name, Open(dir, identity), code, needles);
    RemoveTree(dir);
  }
  // forged: `plant` returns the identity of the consistently re-sealed copy.
  void Forged(const std::string& name, const std::function<std::string(const std::string&)>& plant, Code code,
              const std::vector<std::string>& needles) {
    const std::string dir = Copy();
    const std::string forged = plant(dir);
    if (forged == identity || forged.size() != 64) {
      check.Report(name, false, "the forgery did not change the archive identity", "a forged identity");
    } else {
      Refuse(name, Open(dir, forged), code, needles);
      Refuse(name + " [genuine digest]", Open(dir, identity), Code::generation_conflict, {"expected digest"});
    }
    RemoveTree(dir);
  }
  // valid forgery: well-formed under its own identity, refused under ours.
  void ValidForgery(const std::string& name, const std::function<std::string(const std::string&)>& plant) {
    const std::string dir = Copy();
    const std::string forged = plant(dir);
    if (forged == identity || forged.size() != 64) {
      check.Report(name, false, "the forgery did not change the archive identity", "a forged identity");
    } else {
      check.Accepted(name + " [control: consistent under its own digest]", Open(dir, forged));
      Refuse(name + " [genuine digest]", Open(dir, identity), Code::generation_conflict, {"expected digest"});
    }
    RemoveTree(dir);
  }
};

// Edit a file through a text transformation.
void EditFile(const std::string& path, const std::function<std::string(std::string)>& edit) {
  WriteFile(path, edit(ReadFile(path)));
}

// Replace the single occurrence of `from`; an absent pattern leaves a marker
// that makes the case fail loudly instead of silently testing nothing.
std::string Replace(std::string text, const std::string& from, const std::string& to) {
  const std::size_t at = text.find(from);
  if (at == std::string::npos) return "PATTERN-NOT-FOUND " + from;
  return text.replace(at, from.size(), to);
}

std::string CrLf(std::string text) {
  std::string out;
  for (char c : text) {
    if (c == '\n') out.push_back('\r');
    out.push_back(c);
  }
  return out;
}

std::string DuplicateFirstLine(std::string text) {
  const std::size_t end = text.find('\n');
  return text.substr(0, end + 1) + text;
}

std::string SwapFirstTwoLines(std::string text) {
  const std::size_t a = text.find('\n');
  const std::size_t b = text.find('\n', a + 1);
  return text.substr(a + 1, b - a) + text.substr(0, a + 1) + text.substr(b + 1);
}

std::string DropFinalByte(std::string text) {
  text.pop_back();
  return text;
}

std::string DropLine(std::string text, const std::string& key) {
  const std::size_t at = text.compare(0, key.size() + 1, key + "=") == 0 ? 0 : text.find("\n" + key + "=") + 1;
  if (at == 0 && text.compare(0, key.size() + 1, key + "=") != 0) return "PATTERN-NOT-FOUND " + key;
  return text.erase(at, text.find('\n', at) - at + 1);
}

// Replace the value of `key`.
std::string SetValue(std::string text, const std::string& key, const std::string& value) {
  const bool first = text.compare(0, key.size() + 1, key + "=") == 0;
  const std::size_t found = first ? 0 : text.find("\n" + key + "=");
  if (found == std::string::npos) return "PATTERN-NOT-FOUND " + key;
  const std::size_t at = first ? 0 : found + 1;
  return text.replace(at, text.find('\n', at) - at, key + "=" + value);
}

void Truncate(const std::string& path, std::size_t size) {
  std::string bytes = ReadFile(path);
  bytes.resize(size, '\0');
  WriteFile(path, bytes);
}

const char* const kCut1 = "epochs/0000000001";
const char* const kCut2 = "epochs/0000000002";

}  // namespace

int main(int argc, char** argv) {
  std::vector<std::string> args;
  if (!ParseArgs(argc, argv, {"--scratch"}, &args)) return 2;
  Lab lab;
  lab.scratch = args[0];
  if (!FreshDirectory(lab.scratch)) {
    std::fprintf(stderr, "cannot create the scratch directory %s\n", lab.scratch.c_str());
    return 2;
  }
  Checker& check = lab.check;
  lab.pristine = lab.scratch + "/pristine";
  {
    const Result<std::string> written = WriteFixture(lab.pristine, lab.spec);
    if (!check.Accepted("setup.pristine_written", written)) return check.Finish(kProgram);
    lab.identity = written.value();
  }
  const std::string pristine_tree = TreeDigest(lab.pristine);
  // A second, different series of the same shape (another key and run).
  const std::string other = lab.scratch + "/other";
  std::string other_identity;
  {
    FixtureSpec spec = lab.spec;
    spec.key = lab.spec.key + 77;
    spec.run_id = "fixture-b";
    const Result<std::string> written = WriteFixture(other, spec);
    if (!check.Accepted("setup.other_series_written", written)) return check.Finish(kProgram);
    other_identity = written.value();
  }
  // Controls: the pristine archive opens and verifies; an untouched copy too.
  {
    Result<Series> series = lab.Open(lab.pristine, lab.identity);
    check.Accepted("control.pristine_opens", series);
    if (series.ok()) check.Accepted("control.pristine_verifies", series.value().VerifyAll(VerifyOptions()));
    const std::string dir = lab.Copy();
    check.Accepted("control.untouched_copy_opens", lab.Open(dir, lab.identity));
    check.Equal("control.forge_is_identity_on_untouched_copy", ForgeSealTree(dir), lab.identity);
    RemoveTree(dir);
  }

  // =========================================================================
  // A. Single-byte corruption (raw)
  // =========================================================================
  lab.Raw("flip.grid_array", [](const std::string& d) { FlipByte(d + "/grid/r_face_m.bin", 5); }, Code::corrupt,
          {"SHA-256 mismatch", "file: grid/r_face_m.bin"});
  lab.Raw("flip.epoch_txt", [](const std::string& d) { FlipByte(d + "/" + kCut1 + "/epoch.txt", 3); },
          Code::corrupt, {"SHA-256 mismatch", "file: epochs/0000000001/epoch.txt", "cut: 1"});
  lab.Raw("flip.config_txt", [](const std::string& d) { FlipByte(d + "/config.txt", 9); }, Code::corrupt,
          {"SHA-256 mismatch", "file: config.txt"});
  lab.Raw("flip.index_tsv", [](const std::string& d) { FlipByte(d + "/index.tsv", 100); }, Code::corrupt,
          {"index.tsv hashes to", "index_digest"});
  lab.Raw("flip.series_txt", [](const std::string& d) { FlipByte(d + "/series.txt", 10); }, Code::corrupt,
          {"the seal", "file: SEALED", "record: series.txt"});
  lab.Raw("flip.sealed", [](const std::string& d) { FlipByte(d + "/SEALED", 0); }, Code::corrupt,
          {"the seal", "file: SEALED", "record: series.txt"});
  lab.Raw("seal.upper_case", [](const std::string& d) {
            EditFile(d + "/SEALED", [](std::string t) {
              for (char& c : t) c = (c >= 'a' && c <= 'f') ? static_cast<char>(c - 32) : c;
              return t;
            });
          }, Code::corrupt, {"SEALED", "64 lowercase"});
  lab.Raw("seal.without_lf", [](const std::string& d) { EditFile(d + "/SEALED", DropFinalByte); }, Code::corrupt,
          {"SEALED"});
  lab.Raw("seal.crlf", [](const std::string& d) { EditFile(d + "/SEALED", CrLf); }, Code::corrupt, {"SEALED"});
  lab.Raw("seal.empty", [](const std::string& d) { WriteFile(d + "/SEALED", ""); }, Code::corrupt, {"SEALED"});
  lab.Raw("seal.second_line", [](const std::string& d) {
            EditFile(d + "/SEALED", [](std::string t) { return t + t; });
          }, Code::corrupt, {"SEALED"});
  {
    // A cut array is hash-checked when it is selected, BEFORE any data is
    // handed out (C3): the archive opens, the damaged record is refused, the
    // neighbouring record is still served.
    const std::string dir = lab.Copy();
    FlipByte(dir + "/" + kCut1 + "/mass.bin", 17);
    FlipByte(dir + "/epochs/0000000000/ledger.tsv", 2);
    FlipByte(dir + "/tracks/limits.tsv", 1);
    Result<Series> series = lab.Open(dir, lab.identity);
    if (check.Accepted("flip.cut_array [archive opens: arrays are checked on selection]", series)) {
      Result<Window> window = series.value().Cover(0.0, 20.0, Uses());
      if (check.Accepted("flip.cut_array [window]", window)) {
        lab.Refuse("flip.cut_array", window.value().Read(1, "mass"), Code::corrupt,
                   {"SHA-256 mismatch", "file: epochs/0000000001/mass.bin", "cut: 1"});
        Result<ArrayPtr> pr = window.value().Read(1, "pr");
        check.True("flip.cut_array [intact neighbour still served]",
                   pr.ok() && *pr.value()->f64() == FixtureF64(lab.spec, 1, "pr"), "pr of cut 1 identical");
        lab.Refuse("flip.cut_array [refused again, not cached]", window.value().Read(1, "mass"), Code::corrupt,
                   {"SHA-256 mismatch"});
        lab.Refuse("flip.ledger_tsv", window.value().Ledger(0), Code::corrupt,
                   {"SHA-256 mismatch", "file: epochs/0000000000/ledger.tsv"});
      }
      lab.Refuse("flip.track_table", series.value().bundle().ReadText("tracks/limits.tsv"), Code::corrupt,
                 {"SHA-256 mismatch", "file: tracks/limits.tsv"});
      lab.Refuse("flip.cut_array [verify-all]", series.value().VerifyAll(VerifyOptions()), Code::corrupt,
                 {"SHA-256 mismatch"});
    }
    RemoveTree(dir);
  }
  {
    // Every file of the archive, three byte positions each (first, keyed,
    // last): open + verify-all must refuse with corrupt each time.
    const std::string dir = lab.Copy();
    std::vector<std::string> files;
    std::error_code ec;
    for (fs::recursive_directory_iterator it(dir, ec), end; !ec && it != end; it.increment(ec)) {
      if (it->is_regular_file(ec)) files.push_back(fs::relative(it->path(), dir, ec).generic_string());
    }
    std::sort(files.begin(), files.end());
    std::size_t trials = 0, refused = 0;
    std::string first_accepted;
    for (const std::string& file : files) {
      const std::size_t size = ReadFile(dir + "/" + file).size();
      const std::size_t offsets[3] = {0, static_cast<std::size_t>(KeyedU64(5, file, 0, 0) % size), size - 1};
      for (std::size_t offset : offsets) {
        ++trials;
        FlipByte(dir + "/" + file, offset);
        Result<Series> series = lab.Open(dir, lab.identity);
        bool caught = !series.ok() && series.error().code == Code::corrupt;
        if (series.ok()) {
          Result<VerifyReport> report = series.value().VerifyAll(VerifyOptions());
          caught = !report.ok() && report.error().code == Code::corrupt;
        }
        if (caught) {
          ++refused;
        } else if (first_accepted.empty()) {
          first_accepted = file + "@" + std::to_string(offset);
        }
        FlipByte(dir + "/" + file, offset);  // restore
      }
    }
    check.Report("flip.every_file_three_positions", refused == trials && files.size() == 64,
                 std::to_string(refused) + " of " + std::to_string(trials) + " single-byte flips in " +
                     std::to_string(files.size()) + " files refused as corrupt" +
                     (first_accepted.empty() ? "" : " (first accepted: " + first_accepted + ")"),
                 "192 of 192 single-byte flips in 64 files refused as corrupt");
    Result<Series> restored = lab.Open(dir, lab.identity);
    check.True("flip.every_file [control: restored copy verifies]",
               restored.ok() && restored.value().VerifyAll(VerifyOptions()).ok() && TreeDigest(dir) == pristine_tree,
               "after restoring every byte the copy is pristine again");
    RemoveTree(dir);
  }

  // =========================================================================
  // B. Tampered inventory rows under a valid seal (forged)
  // =========================================================================
  // The lie stays in the row (rehash_rows = false); the chain is kept
  // consistent so that the lie is the only defect.
  const auto forge_row = [](const std::string& dir, const std::string& path,
                            const std::function<void(ForgeRow*)>& edit) {
    std::vector<ForgeRow> rows = ForgeLoadIndex(dir);
    ForgeRow* row = ForgeFind(&rows, path);
    if (row != nullptr) edit(row);
    ForgeOptions options;
    options.rehash_rows = false;
    return ForgeSeal(dir, rows, options);
  };
  const std::string cut1_mass = std::string(kCut1) + "/mass.bin";
  {
    // Row hash of a lazily read array: the archive opens under the forged
    // identity, the record is refused when selected.
    const std::string dir = lab.Copy();
    const std::string forged = forge_row(dir, cut1_mass, [](ForgeRow* r) { r->sha256 = std::string(64, 'a'); });
    Result<Series> series = lab.Open(dir, forged);
    if (check.Accepted("row.hash [archive opens under the forged identity]", series)) {
      Result<Window> window = series.value().Cover(0.0, 20.0, Uses());
      if (window.ok()) {
        lab.Refuse("row.hash", window.value().Read(1, "mass"), Code::corrupt,
                   {"SHA-256 mismatch", "file: epochs/0000000001/mass.bin"});
      }
      lab.Refuse("row.hash [verify-all]", series.value().VerifyAll(VerifyOptions()), Code::corrupt,
                 {"SHA-256 mismatch"});
    }
    lab.Refuse("row.hash [genuine digest]", lab.Open(dir, lab.identity), Code::generation_conflict,
               {"expected digest"});
    RemoveTree(dir);
  }
  lab.Forged("row.hash_of_grid_array", [&](const std::string& d) {
               return forge_row(d, "grid/theta_face_rad.bin", [](ForgeRow* r) { r->sha256 = std::string(64, 'b'); });
             }, Code::corrupt, {"SHA-256 mismatch", "file: grid/theta_face_rad.bin"});
  lab.Forged("row.hash_of_config", [&](const std::string& d) {
               return forge_row(d, "config.txt", [](ForgeRow* r) { r->sha256 = std::string(64, 'c'); });
             }, Code::corrupt, {"SHA-256 mismatch", "file: config.txt"});
  lab.Forged("row.bytes_of_array", [&](const std::string& d) {
               return forge_row(d, cut1_mass, [](ForgeRow* r) { r->bytes = "56"; });
             }, Code::corrupt, {"inconsistent", "epochs/0000000001/mass.bin"});
  lab.Forged("row.bytes_of_text", [&](const std::string& d) {
               return forge_row(d, std::string(kCut1) + "/ledger.tsv", [](ForgeRow* r) {
                 r->bytes = std::to_string(std::strtoull(r->bytes.c_str(), nullptr, 10) + 1);
               });
             }, Code::corrupt, {"bytes but the inventory says", "epochs/0000000001/ledger.tsv"});
  lab.Forged("row.shape_transposed", [&](const std::string& d) {
               return forge_row(d, cut1_mass, [](ForgeRow* r) { r->shape = "2,3"; });
             }, Code::corrupt, {"requires array f64 shape 3,2", "epochs/0000000001/mass.bin"});
  lab.Forged("row.shape_flattened", [&](const std::string& d) {
               return forge_row(d, cut1_mass, [](ForgeRow* r) { r->shape = "6"; });
             }, Code::corrupt, {"requires array f64 shape 3,2"});
  lab.Forged("row.shape_of_face_array", [&](const std::string& d) {
               return forge_row(d, std::string(kCut1) + "/flux_r.bin", [](ForgeRow* r) { r->shape = "2,4"; });
             }, Code::corrupt, {"requires array f64 shape 4,2", "flux_r.bin"});
  lab.Forged("row.dtype", [&](const std::string& d) {
               return forge_row(d, cut1_mass, [](ForgeRow* r) { r->dtype = "u64"; });
             }, Code::corrupt, {"requires array f64", "epochs/0000000001/mass.bin"});
  lab.Forged("row.dtype_unknown", [&](const std::string& d) {
               return forge_row(d, cut1_mass, [](ForgeRow* r) { r->dtype = "f32"; r->bytes = "24"; });
             }, Code::corrupt, {"unknown dtype"});
  lab.Forged("row.unit", [&](const std::string& d) {
               return forge_row(d, cut1_mass, [](ForgeRow* r) { r->unit = "g"; });
             }, Code::corrupt, {"unit kg", "epochs/0000000001/mass.bin"});
  lab.Forged("row.kind", [&](const std::string& d) {
               return forge_row(d, std::string(kCut1) + "/ledger.tsv", [](ForgeRow* r) { r->kind = "meta"; });
             }, Code::corrupt, {"ledger.tsv"});
  lab.Forged("row.sha256_upper_case", [&](const std::string& d) {
               return forge_row(d, cut1_mass, [](ForgeRow* r) {
                 for (char& c : r->sha256) c = (c >= 'a' && c <= 'f') ? static_cast<char>(c - 32) : c;
                 if (r->sha256.find_first_of("ABCDEF") == std::string::npos) r->sha256[0] = 'A';
               });
             }, Code::corrupt, {"sha256"});

  // =========================================================================
  // C. Deleted and added files
  // =========================================================================
  lab.Raw("deleted.cut", [](const std::string& d) { RemoveTree(d + "/" + kCut1); }, Code::corrupt,
          {"missing", "epochs/0000000001"});
  lab.Raw("deleted.array", [](const std::string& d) { RemoveTree(d + "/" + kCut2 + "/etot.bin"); }, Code::corrupt,
          {"missing", "epochs/0000000002/etot.bin"});
  lab.Raw("deleted.epoch_txt", [](const std::string& d) { RemoveTree(d + "/" + kCut2 + "/epoch.txt"); },
          Code::corrupt, {"missing", "epochs/0000000002/epoch.txt"});
  lab.Raw("deleted.config", [](const std::string& d) { RemoveTree(d + "/config.txt"); }, Code::corrupt,
          {"missing", "config.txt"});
  lab.Raw("deleted.grid", [](const std::string& d) { RemoveTree(d + "/grid"); }, Code::corrupt, {"missing", "grid/"});
  lab.Raw("deleted.index", [](const std::string& d) { RemoveTree(d + "/index.tsv"); }, Code::corrupt,
          {"missing", "index.tsv"});
  lab.Raw("deleted.series_txt", [](const std::string& d) { RemoveTree(d + "/series.txt"); }, Code::corrupt,
          {"missing", "series.txt"});
  lab.Raw("deleted.track_table", [](const std::string& d) { RemoveTree(d + "/tracks/limits.tsv"); }, Code::corrupt,
          {"missing", "tracks/limits.tsv"});
  // Deletions hidden by a consistent re-sealing.
  const auto drop_rows = [](const std::string& dir, const std::string& prefix, const ForgeOptions& options) {
    std::vector<ForgeRow> kept;
    for (const ForgeRow& row : ForgeLoadIndex(dir)) {
      if (row.path.compare(0, prefix.size(), prefix) != 0) kept.push_back(row);
    }
    return ForgeSeal(dir, kept, options);
  };
  lab.Forged("deleted.middle_cut_resealed", [&](const std::string& d) {
               RemoveTree(d + "/" + kCut1);
               return drop_rows(d, std::string(kCut1) + "/", ForgeOptions());
             }, Code::corrupt, {"cut 1", "missing"});
  lab.Forged("deleted.required_array_resealed", [&](const std::string& d) {
               RemoveTree(d + "/" + kCut2 + "/etot.bin");
               return drop_rows(d, std::string(kCut2) + "/etot.bin", ForgeOptions());
             }, Code::corrupt, {"required record", "epochs/0000000002/etot.bin", "missing"});
  lab.Forged("deleted.ledger_resealed", [&](const std::string& d) {
               RemoveTree(d + "/" + kCut2 + "/ledger.tsv");
               return drop_rows(d, std::string(kCut2) + "/ledger.tsv", ForgeOptions());
             }, Code::corrupt, {"required record", "ledger.tsv"});
  lab.Forged("deleted.last_cut_resealed_count_unchanged", [&](const std::string& d) {
               RemoveTree(d + "/" + kCut2);
               return drop_rows(d, std::string(kCut2) + "/", ForgeOptions());
             }, Code::corrupt, {"cut 2", "missing"});
  // A truncated series with fully consistent metadata is a well-formed
  // archive of its own: only the out-of-band identity refuses it.
  lab.ValidForgery("deleted.last_cut_fully_rewritten", [&](const std::string& d) {
    RemoveTree(d + "/" + kCut2);
    EditFile(d + "/series.txt", [](std::string t) {
      return SetValue(SetValue(std::move(t), "cuts", "2"), "coverage_end_s", "10");
    });
    return drop_rows(d, std::string(kCut2) + "/", ForgeOptions());
  });
  lab.ValidForgery("deleted.optional_cache_resealed", [&](const std::string& d) {
    RemoveTree(d + "/epochs/0000000000/rho.bin");
    return drop_rows(d, "epochs/0000000000/rho.bin", ForgeOptions());
  });
  // Added files that the inventory does not list.
  lab.Raw("added.unindexed_array", [](const std::string& d) {
            WriteFile(d + "/epochs/0000000000/extra.bin", std::string(48, 'x'));
          }, Code::corrupt, {"unindexed file", "epochs/0000000000/extra.bin"});
  lab.Raw("added.unindexed_root_file", [](const std::string& d) { WriteFile(d + "/notes.txt", "a=1\n"); },
          Code::corrupt, {"unindexed file", "notes.txt"});
  lab.Raw("added.hidden_file", [](const std::string& d) { WriteFile(d + "/grid/.hidden", "x"); }, Code::corrupt,
          {"unindexed file", "grid/.hidden"});
  lab.Raw("added.leftover_temporary", [](const std::string& d) { WriteFile(d + "/index.tsv.tmp", "x"); },
          Code::corrupt, {"unindexed file", "index.tsv.tmp"});
  lab.Raw("added.empty_directory", [](const std::string& d) {
            std::error_code ec;
            fs::create_directory(d + "/epochs/0000000009", ec);
          }, Code::corrupt, {"unindexed directory", "epochs/0000000009"});
  lab.Raw("added.extra_cut_copy", [](const std::string& d) {
            std::error_code ec;
            fs::copy(d + "/" + kCut2, d + "/epochs/0000000003", fs::copy_options::recursive, ec);
          }, Code::corrupt, {"unindexed", "epochs/0000000003"});
  lab.Raw("added.fifo", [](const std::string& d) { ::mkfifo((d + "/epochs/0000000000/pipe.bin").c_str(), 0600); },
          Code::corrupt, {"not a regular file", "epochs/0000000000/pipe.bin"});
  lab.Raw("replaced.array_by_fifo", [&](const std::string& d) {
            RemoveTree(d + "/" + cut1_mass);
            ::mkfifo((d + "/" + cut1_mass).c_str(), 0600);
          }, Code::corrupt, {"epochs/0000000001/mass.bin"});
  lab.Raw("replaced.array_by_directory", [&](const std::string& d) {
            RemoveTree(d + "/" + cut1_mass);
            std::error_code ec;
            fs::create_directory(d + "/" + cut1_mass, ec);
          }, Code::corrupt, {"epochs/0000000001/mass.bin"});
  {
    // Files that vanish or change AFTER the archive was opened: the window
    // request refuses (C3 "A missing cut invalidates the interval") and a
    // record selected later is refused when it is read.
    const std::string dir = lab.Copy();
    Result<Series> series = lab.Open(dir, lab.identity);
    if (check.Accepted("after_open.control_opens", series)) {
      Result<Window> before = series.value().Cover(0.0, 20.0, Uses());
      check.Accepted("after_open.control_window", before);
      RemoveTree(dir + "/" + cut1_mass);
      lab.Refuse("after_open.deleted_array_window_refused", series.value().Cover(0.0, 20.0, Uses()),
                 Code::missing_coverage, {"cut 1", "missing or altered", "invalidates the interval"});
      lab.Refuse("after_open.deleted_array_window_refused_partial", series.value().Cover(5.0, 15.0, Uses()),
                 Code::missing_coverage, {"cut 1"});
      if (before.ok()) {
        lab.Refuse("after_open.deleted_array_read_refused", before.value().Read(1, "mass"), Code::corrupt,
                   {"missing", "file: epochs/0000000001/mass.bin"});
      }
      Truncate(dir + "/" + kCut2 + "/etot.bin", 40);
      if (before.ok()) {
        lab.Refuse("after_open.truncated_array_read_refused", before.value().Read(2, "etot"), Code::corrupt,
                   {"40 bytes but the inventory says 48", "file: epochs/0000000002/etot.bin"});
      }
      Truncate(dir + "/" + kCut2 + "/pr.bin", 56);
      if (before.ok()) {
        lab.Refuse("after_open.overlong_array_read_refused", before.value().Read(2, "pr"), Code::corrupt,
                   {"56 bytes but the inventory says 48"});
      }
      RemoveTree(dir + "/epochs/0000000000");
      lab.Refuse("after_open.deleted_cut_window_refused", series.value().Cover(0.0, 5.0, Uses()),
                 Code::missing_coverage, {"cut 0", "invalidates the interval"});
    }
    RemoveTree(dir);
  }

  // =========================================================================
  // D. Duplicated and unsorted rows, malformed index (forged)
  // =========================================================================
  const auto no_rehash = []() {
    ForgeOptions options;
    options.rehash_rows = false;
    options.rechain = false;
    options.fix_grid_digest = false;
    return options;
  };
  lab.Forged("index.duplicated_row", [&](const std::string& d) {
               std::vector<ForgeRow> rows = ForgeLoadIndex(d);
               rows.insert(rows.begin() + 5, rows[5]);
               return ForgeSeal(d, rows, no_rehash());
             }, Code::corrupt, {"duplicate record", "file: index.tsv"});
  lab.Forged("index.duplicated_row_at_end", [&](const std::string& d) {
               std::vector<ForgeRow> rows = ForgeLoadIndex(d);
               rows.push_back(rows[3]);
               return ForgeSeal(d, rows, no_rehash());
             }, Code::corrupt, {"file: index.tsv"});
  lab.Forged("index.unsorted_rows", [&](const std::string& d) {
               std::vector<ForgeRow> rows = ForgeLoadIndex(d);
               std::swap(rows[7], rows[8]);
               return ForgeSeal(d, rows, no_rehash());
             }, Code::corrupt, {"not sorted", "file: index.tsv"});
  lab.Forged("index.reversed_rows", [&](const std::string& d) {
               std::vector<ForgeRow> rows = ForgeLoadIndex(d);
               std::reverse(rows.begin(), rows.end());
               return ForgeSeal(d, rows, no_rehash());
             }, Code::corrupt, {"not sorted"});
  const auto forge_index_text = [](const std::string& d, const std::function<std::string(std::string)>& edit) {
    return ForgeSealIndexText(d, "series.txt", edit(ReadFile(d + "/index.tsv")));
  };
  lab.Forged("index.wrong_header", [&](const std::string& d) {
               return forge_index_text(d, [](std::string t) { return Replace(std::move(t), "sha256\n", "md5\n"); });
             }, Code::corrupt, {"header", "file: index.tsv"});
  lab.Forged("index.missing_final_lf", [&](const std::string& d) { return forge_index_text(d, DropFinalByte); },
             Code::corrupt, {"file: index.tsv"});
  lab.Forged("index.crlf", [&](const std::string& d) { return forge_index_text(d, CrLf); }, Code::corrupt,
             {"file: index.tsv"});
  lab.Forged("index.blank_line", [&](const std::string& d) {
               return forge_index_text(d, [](std::string t) { return t + "\n"; });
             }, Code::corrupt, {"file: index.tsv"});
  lab.Forged("index.extra_column", [&](const std::string& d) {
               return forge_index_text(d, [](std::string t) { return Replace(std::move(t), "\tconfig\t", "\tconfig\tx\t"); });
             }, Code::corrupt, {"7 tab-separated", "file: index.tsv"});
  lab.Forged("index.empty", [&](const std::string& d) {
               return forge_index_text(d, [](std::string) { return std::string(); });
             }, Code::corrupt, {"file: index.tsv"});
  lab.Forged("index.header_only", [&](const std::string& d) {
               return forge_index_text(d, [](std::string) { return std::string(ForgeHeader()); });
             }, Code::corrupt, {"unindexed"});

  // =========================================================================
  // E. Paths: absolute, traversal, symbolic links
  // =========================================================================
  // The forged path points at the REAL file, so a reader that followed it
  // would find matching bytes; it must refuse on the path alone.
  lab.Forged("path.absolute", [&](const std::string& d) {
               std::vector<ForgeRow> rows = ForgeLoadIndex(d);
               ForgeFind(&rows, "config.txt")->path = fs::absolute(d + "/config.txt").string();
               return ForgeSeal(d, rows, no_rehash());
             }, Code::corrupt, {"absolute path", "file: index.tsv"});
  lab.Forged("path.parent_traversal_inside", [&](const std::string& d) {
               std::vector<ForgeRow> rows = ForgeLoadIndex(d);
               ForgeFind(&rows, "config.txt")->path = "epochs/../config.txt";
               return ForgeSeal(d, rows, no_rehash());
             }, Code::corrupt, {"parent traversal", "file: index.tsv"});
  lab.Forged("path.parent_traversal_outside", [&](const std::string& d) {
               std::vector<ForgeRow> rows = ForgeLoadIndex(d);
               ForgeFind(&rows, "config.txt")->path = "../pristine/config.txt";
               return ForgeSeal(d, rows, no_rehash());
             }, Code::corrupt, {"parent traversal", "file: index.tsv"});
  lab.Forged("path.dot_component", [&](const std::string& d) {
               std::vector<ForgeRow> rows = ForgeLoadIndex(d);
               ForgeFind(&rows, "config.txt")->path = "./config.txt";
               return ForgeSeal(d, rows, no_rehash());
             }, Code::corrupt, {"file: index.tsv"});
  lab.Forged("path.backslash", [&](const std::string& d) {
               std::vector<ForgeRow> rows = ForgeLoadIndex(d);
               ForgeFind(&rows, "grid/r_face_m.bin")->path = "grid\\r_face_m.bin";
               return ForgeSeal(d, rows, no_rehash());
             }, Code::corrupt, {"file: index.tsv"});
  // Symbolic links whose targets hold exactly the expected bytes.
  const std::string outside = lab.scratch + "/outside";
  const auto fresh_outside = [&]() {
    FreshDirectory(outside);
    return outside;
  };
  lab.Raw("symlink.file_absolute_target", [&](const std::string& d) {
            fresh_outside();
            std::error_code ec;
            fs::rename(d + "/" + cut1_mass, outside + "/mass.bin", ec);
            fs::create_symlink(fs::absolute(outside + "/mass.bin"), d + "/" + cut1_mass, ec);
          }, Code::corrupt, {"symbolic link", "epochs/0000000001/mass.bin"});
  lab.Raw("symlink.file_relative_target", [&](const std::string& d) {
            fresh_outside();
            std::error_code ec;
            fs::rename(d + "/" + cut1_mass, outside + "/mass.bin", ec);
            fs::create_symlink("../../../outside/mass.bin", d + "/" + cut1_mass, ec);
          }, Code::corrupt, {"symbolic link", "epochs/0000000001/mass.bin"});
  lab.Raw("symlink.file_inside_archive", [&](const std::string& d) {
            // tag_mass_0.bin -> mass.bin (a link that stays inside the tree).
            std::error_code ec;
            fs::remove(d + "/" + kCut1 + "/tag_mass_0.bin", ec);
            fs::create_symlink("mass.bin", d + "/" + kCut1 + "/tag_mass_0.bin", ec);
          }, Code::corrupt, {"symbolic link", "epochs/0000000001/tag_mass_0.bin"});
  lab.Raw("symlink.cut_directory", [&](const std::string& d) {
            fresh_outside();
            std::error_code ec;
            fs::rename(d + "/" + kCut1, outside + "/cut1", ec);
            fs::create_directory_symlink(fs::absolute(outside + "/cut1"), d + "/" + kCut1, ec);
          }, Code::corrupt, {"symbolic link", "epochs/0000000001"});
  lab.Raw("symlink.grid_directory", [&](const std::string& d) {
            fresh_outside();
            std::error_code ec;
            fs::rename(d + "/grid", outside + "/grid", ec);
            fs::create_directory_symlink("../outside/grid", d + "/grid", ec);
          }, Code::corrupt, {"symbolic link", "grid"});
  lab.Raw("symlink.epochs_directory", [&](const std::string& d) {
            fresh_outside();
            std::error_code ec;
            fs::rename(d + "/epochs", outside + "/epochs", ec);
            fs::create_directory_symlink(fs::absolute(outside + "/epochs"), d + "/epochs", ec);
          }, Code::corrupt, {"symbolic link", "epochs"});
  for (const char* name : {"SEALED", "series.txt", "index.tsv", "config.txt"}) {
    lab.Raw(std::string("symlink.") + name, [&](const std::string& d) {
              fresh_outside();
              std::error_code ec;
              fs::rename(d + "/" + name, outside + "/" + name, ec);
              fs::create_symlink(fs::absolute(outside + "/" + name), d + "/" + name, ec);
            }, Code::corrupt, {"symbolic link", name});
  }
  lab.Raw("symlink.dangling_extra", [&](const std::string& d) {
            std::error_code ec;
            fs::create_symlink("nowhere", d + "/grid/dangling.bin", ec);
          }, Code::corrupt, {"symbolic link", "grid/dangling.bin"});
  {
    // The archive directory itself is a link to the genuine archive.
    const std::string link = lab.scratch + "/link-to-pristine";
    std::error_code ec;
    fs::create_directory_symlink(fs::absolute(lab.pristine), link, ec);
    lab.Refuse("symlink.archive_directory", lab.Open(link, lab.identity), Code::corrupt, {"symbolic link"});
    fs::remove(link, ec);
  }
  {
    // A link swapped in after the archive was opened.
    const std::string dir = lab.Copy();
    fresh_outside();
    Result<Series> series = lab.Open(dir, lab.identity);
    if (check.Accepted("symlink.after_open [control opens]", series)) {
      Result<Window> window = series.value().Cover(0.0, 20.0, Uses());
      std::error_code ec;
      fs::rename(dir + "/" + cut1_mass, outside + "/mass.bin", ec);
      fs::create_symlink(fs::absolute(outside + "/mass.bin"), dir + "/" + cut1_mass, ec);
      if (window.ok()) {
        lab.Refuse("symlink.after_open_read_refused", window.value().Read(1, "mass"), Code::corrupt,
                   {"symbolic link", "epochs/0000000001/mass.bin"});
      }
      lab.Refuse("symlink.after_open_window_refused", series.value().Cover(0.0, 20.0, Uses()),
                 Code::missing_coverage, {"cut 1", "missing or altered"});
    }
    RemoveTree(dir);
  }
  RemoveTree(outside);

  // =========================================================================
  // F. Identity and schema
  // =========================================================================
  lab.Refuse("digest.wrong_expected", lab.Open(lab.pristine, other_identity), Code::generation_conflict,
             {"expected digest", lab.identity});
  lab.Refuse("digest.of_other_series_on_this_directory", lab.Open(other, lab.identity), Code::generation_conflict,
             {"expected digest"});
  lab.Refuse("digest.one_character_off", lab.Open(lab.pristine, lab.identity.substr(0, 63) +
                                                                    (lab.identity[63] == '0' ? "1" : "0")),
             Code::generation_conflict, {"expected digest"});
  lab.Refuse("digest.upper_case", lab.Open(lab.pristine, std::string(64, 'A')), Code::invalid_input,
             {"64 lowercase"});
  lab.Refuse("digest.too_short", lab.Open(lab.pristine, lab.identity.substr(0, 63)), Code::invalid_input,
             {"64 lowercase"});
  lab.Refuse("digest.empty", lab.Open(lab.pristine, ""), Code::invalid_input, {"64 lowercase"});
  lab.Refuse("schema.caller_requires_other_version", Series::Open(lab.pristine, lab.identity, "amhd-series-2"),
             Code::unsupported, {"amhd-series-1"});
  lab.Refuse("schema.caller_requires_nothing", Series::Open(lab.pristine, lab.identity, ""), Code::unsupported,
             {"amhd-series-1"});
  const auto forge_root = [](const std::string& d, const std::function<std::string(std::string)>& edit) {
    EditFile(d + "/series.txt", edit);
    return ForgeSealOnly(d);
  };
  lab.Forged("schema.unknown_version", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "schema", "amhd-series-2"); });
             }, Code::unsupported, {"amhd-series-2", "file: series.txt"});
  lab.Forged("schema.other_family", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "schema", "amhd-checkpoint-1"); });
             }, Code::unsupported, {"amhd-checkpoint-1"});
  lab.Forged("schema.upper_case", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "schema", "AMHD-SERIES-1"); });
             }, Code::unsupported, {"AMHD-SERIES-1"});
  lab.Forged("schema.missing", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return DropLine(std::move(t), "schema"); });
             }, Code::corrupt, {"schema", "file: series.txt"});
  lab.Forged("schema.empty", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "schema", ""); });
             }, Code::corrupt, {"schema", "file: series.txt"});
  lab.Forged("root.unknown_units", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "units", "cgs"); });
             }, Code::unsupported, {"units", "file: series.txt"});
  lab.Forged("root.unknown_geometry", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "geometry", "cartesian-2d"); });
             }, Code::unsupported, {"geometry", "file: series.txt"});
  lab.Forged("root.left_handed", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "handedness", "left"); });
             }, Code::unsupported, {"handedness"});

  // =========================================================================
  // G. Malformed metadata under a valid seal (forged)
  // =========================================================================
  // series.txt: only the seal is re-derived.
  const struct {
    const char* name;
    std::function<std::string(std::string)> edit;
    const char* needle;
  } root_cases[] = {
      {"duplicate_key", DuplicateFirstLine, "duplicate key"},
      {"unsorted_keys", SwapFirstTwoLines, "sorted"},
      {"tab_in_value", [](std::string t) { return Replace(std::move(t), "compiler=g++ ", "compiler=g++\t"); }, "tab"},
      {"crlf", CrLf, "carriage return"},
      {"missing_final_lf", DropFinalByte, "final LF"},
      {"nan", [](std::string t) { return SetValue(std::move(t), "gamma", "nan"); }, "gamma"},
      {"infinity", [](std::string t) { return SetValue(std::move(t), "mu0_H_m", "inf"); }, "mu0_H_m"},
      {"negative_infinity", [](std::string t) { return SetValue(std::move(t), "coverage_begin_s", "-inf"); },
       "coverage_begin_s"},
      {"padded_integer", [](std::string t) { return SetValue(std::move(t), "cuts", "03"); }, "padded"},
      {"number_not_round_trip", [](std::string t) { return SetValue(std::move(t), "gamma", "1.6666666666666666"); },
       "round-trip"},
      {"number_short_form", [](std::string t) { return SetValue(std::move(t), "gamma", "1.67"); }, "round-trip"},
      {"number_hexadecimal", [](std::string t) { return SetValue(std::move(t), "gamma", "0x1.aaaaaaaaaaaabp+0"); },
       "gamma"},
      {"unknown_key", [](std::string t) { return t + "zeta=1\n"; }, "unknown key"},
      {"missing_required_key", [](std::string t) { return DropLine(std::move(t), "gamma"); }, "required key"},
      {"missing_index_digest", [](std::string t) { return DropLine(std::move(t), "index_digest"); }, "index_digest"},
      {"empty_required_value", [](std::string t) { return SetValue(std::move(t), "run_id", ""); }, "run_id"},
      {"blank_line", [](std::string t) { return Replace(std::move(t), "\ncuts=", "\n\ncuts="); }, "blank line"},
      {"space_around_equals", [](std::string t) { return Replace(std::move(t), "cuts=3", "cuts = 3"); }, "identifier"},
      {"byte_order_mark", [](std::string t) { return "\xef\xbb\xbf" + t; }, "identifier"},
      {"nul_byte", [](std::string t) { return Replace(std::move(t), "potential=none", std::string("potential=no\0e", 14)); },
       "control character"},
      {"invalid_utf8", [](std::string t) { return Replace(std::move(t), "potential=none", "potential=\xff\xfe"); },
       "UTF-8"},
      {"comment_line", [](std::string t) { return "# note\n" + t; }, "key=value"},
  };
  for (const auto& c : root_cases) {
    lab.Forged(std::string("metadata.series_txt.") + c.name,
               [&](const std::string& d) { return forge_root(d, c.edit); }, Code::corrupt,
               {c.needle, "file: series.txt"});
  }
  // epoch.txt of cut 1: its row is rehashed and the chain re-derived, but
  // the planted text of cut 1 itself is left alone.
  const auto forge_epoch1 = [](const std::string& d, const std::function<std::string(std::string)>& edit) {
    EditFile(d + "/" + kCut1 + "/epoch.txt", edit);
    ForgeOptions options;
    options.untouched_cut = 1;
    return ForgeSealTree(d, options);
  };
  const struct {
    const char* name;
    std::function<std::string(std::string)> edit;
    const char* needle;
  } epoch_cases[] = {
      {"duplicate_key", DuplicateFirstLine, "duplicate key"},
      {"unsorted_keys", SwapFirstTwoLines, "sorted"},
      {"tab_in_value", [](std::string t) { return SetValue(std::move(t), "scope", "full\tx"); }, "tab"},
      {"crlf", CrLf, "carriage return"},
      {"missing_final_lf", DropFinalByte, "final LF"},
      {"nan", [](std::string t) { return SetValue(std::move(t), "elapsed_s", "nan"); }, "elapsed_s"},
      {"infinity", [](std::string t) { return SetValue(std::move(t), "dt_s", "inf"); }, "dt_s"},
      {"padded_integer", [](std::string t) { return SetValue(std::move(t), "generation", "0110"); }, "padded"},
      {"number_not_round_trip", [](std::string t) { return SetValue(std::move(t), "cfl", "0.35"); }, "round-trip"},
      {"unknown_key", [](std::string t) { return t + "zeta=1\n"; }, "unknown key"},
      {"missing_required_key", [](std::string t) { return DropLine(std::move(t), "generation"); }, "required key"},
      {"negative_integer", [](std::string t) { return SetValue(std::move(t), "accepted_steps", "-1"); },
       "accepted_steps"},
      {"integer_overflow", [](std::string t) { return SetValue(std::move(t), "generation", "18446744073709551616"); },
       "generation"},
      {"mask_beyond_capabilities", [](std::string t) { return SetValue(std::move(t), "capability_mask", "8"); },
       "capability_mask"},
      {"bad_digest", [](std::string t) { return SetValue(std::move(t), "grid_digest", "abc"); }, "grid_digest"},
  };
  for (const auto& c : epoch_cases) {
    lab.Forged(std::string("metadata.epoch_txt.") + c.name,
               [&](const std::string& d) { return forge_epoch1(d, c.edit); }, Code::corrupt,
               {c.needle, "file: epochs/0000000001/epoch.txt", "cut: 1"});
  }
  // config.txt: row and config_digest re-derived.
  const struct {
    const char* name;
    std::function<std::string(std::string)> edit;
    const char* needle;
  } config_cases[] = {
      {"duplicate_key", DuplicateFirstLine, "duplicate key"},
      {"unsorted_keys", SwapFirstTwoLines, "sorted"},
      // config.txt passes the text-record rules first (a tab is a control
      // character there), then the metadata rules.
      {"tab_in_value", [](std::string t) { return SetValue(std::move(t), "problem", "a\tb"); }, "control character"},
      {"crlf", CrLf, "carriage return"},
      {"missing_final_lf", DropFinalByte, "does not end with LF"},
      {"missing_schema_key", [](std::string t) { return DropLine(std::move(t), "schema"); }, "schema"},
  };
  for (const auto& c : config_cases) {
    lab.Forged(std::string("metadata.config_txt.") + c.name, [&](const std::string& d) {
                 EditFile(d + "/config.txt", c.edit);
                 return ForgeSealTree(d);
               }, Code::corrupt, {c.needle, "file: config.txt"});
  }

  // =========================================================================
  // H. Overflow and sizes
  // =========================================================================
  lab.Forged("overflow.shape_product", [&](const std::string& d) {
               return forge_row(d, cut1_mass, [](ForgeRow* r) { r->shape = "4294967296,4294967296"; });
             }, Code::corrupt, {"overflow", "file: index.tsv"});
  lab.Forged("overflow.shape_extent", [&](const std::string& d) {
               return forge_row(d, cut1_mass, [](ForgeRow* r) { r->shape = "18446744073709551616,2"; });
             }, Code::corrupt, {"overflow", "file: index.tsv"});
  lab.Forged("overflow.byte_count_field", [&](const std::string& d) {
               return forge_row(d, cut1_mass, [](ForgeRow* r) { r->bytes = "18446744073709551616"; });
             }, Code::corrupt, {"overflow", "file: index.tsv"});
  lab.Forged("overflow.byte_count_of_product", [&](const std::string& d) {
               return forge_row(d, cut1_mass, [](ForgeRow* r) {
                 r->shape = "4611686018427387904";  // 2^62 elements of 8 bytes: 2^65 bytes
                 r->bytes = "0";
               });
             }, Code::corrupt, {"overflow", "file: index.tsv"});
  lab.Forged("overflow.text_record_size", [&](const std::string& d) {
               return forge_row(d, std::string(kCut1) + "/ledger.tsv",
                                [](ForgeRow* r) { r->bytes = "18446744073709551615"; });
             }, Code::corrupt, {"epochs/0000000001/ledger.tsv"});
  lab.Raw("size.truncated_array", [&](const std::string& d) { Truncate(d + "/" + cut1_mass, 40); }, Code::corrupt,
          {"40 bytes but the inventory says 48", "truncated", "epochs/0000000001/mass.bin"});
  lab.Raw("size.empty_array", [&](const std::string& d) { Truncate(d + "/" + cut1_mass, 0); }, Code::corrupt,
          {"0 bytes but the inventory says 48", "truncated"});
  lab.Raw("size.overlong_array", [&](const std::string& d) { Truncate(d + "/" + cut1_mass, 56); }, Code::corrupt,
          {"56 bytes but the inventory says 48", "over-long", "epochs/0000000001/mass.bin"});
  lab.Raw("size.overlong_array_by_one_byte", [&](const std::string& d) { Truncate(d + "/" + cut1_mass, 49); },
          Code::corrupt, {"49 bytes but the inventory says 48", "over-long"});
  lab.Raw("size.truncated_epoch_txt", [](const std::string& d) {
            const std::string file = d + "/" + kCut1 + "/epoch.txt";
            Truncate(file, ReadFile(file).size() - 7);
          }, Code::corrupt, {"truncated", "epochs/0000000001/epoch.txt"});
  lab.Raw("size.truncated_series_txt", [](const std::string& d) { Truncate(d + "/series.txt", 100); },
          Code::corrupt, {"series.txt"});
  lab.Raw("size.truncated_index", [](const std::string& d) { Truncate(d + "/index.tsv", 1000); }, Code::corrupt,
          {"index.tsv"});
  // Truncation hidden by re-sealing: the byte count no longer matches the
  // shape, which the row rule catches.
  lab.Forged("size.truncated_array_resealed", [&](const std::string& d) {
               Truncate(d + "/" + cut1_mass, 40);
               return ForgeSealTree(d);
             }, Code::corrupt, {"inconsistent", "epochs/0000000001/mass.bin"});
  lab.Forged("size.overlong_array_resealed", [&](const std::string& d) {
               Truncate(d + "/" + cut1_mass, 56);
               return ForgeSealTree(d);
             }, Code::corrupt, {"inconsistent", "epochs/0000000001/mass.bin"});
  {
    // A size taken from a file is never trusted: series.txt replaced by a
    // sparse file just above the metadata limit is refused on its size.
    const std::string dir = lab.Copy();
    const int fd = ::open((dir + "/series.txt").c_str(), O_WRONLY | O_TRUNC);
    const bool made = fd >= 0 && ::ftruncate(fd, static_cast<off_t>(kMaxMetadataBytes) + 1) == 0;
    if (fd >= 0) ::close(fd);
    check.True("size.oversized_metadata [setup: sparse file made]", made, "sparse series.txt of 1 MiB + 1 byte");
    lab.Refuse("size.oversized_metadata", lab.Open(dir, lab.identity), Code::corrupt,
               {"more than the limit", "series.txt"});
    RemoveTree(dir);
  }
  {
    // Generic bundle: a row that claims (2^32 - 1) * 2^32 bytes (the largest
    // extents the row rules admit) for a 16-byte file is refused by the size
    // comparison, with nothing allocated.
    const std::string dir = lab.scratch + "/bundle";
    const std::vector<double> values = {1.0, 2.0};
    Result<BundleWriter> writer = BundleWriter::Create(dir, "amhd-checkpoint-1", "checkpoint.txt");
    Result<std::string> published = Error{};
    if (writer.ok() && writer.value().AddArray("u.bin", ArrayRef::F64("u", {2}, "J", values)).ok()) {
      published = writer.value().Publish(Metadata());
    }
    if (check.Accepted("overflow.bundle [setup]", published)) {
      check.Accepted("overflow.bundle [control opens]",
                     Bundle::Open(dir, "checkpoint.txt", published.value(), "amhd-checkpoint-1"));
      const std::string forged = ForgeSealIndexText(
          dir, "checkpoint.txt",
          Replace(ReadFile(dir + "/index.tsv"), "\t2\tJ\t16\t", "\t4294967295,536870912\tJ\t18446744069414584320\t"));
      lab.Refuse("overflow.huge_declared_size", Bundle::Open(dir, "checkpoint.txt", forged, "amhd-checkpoint-1"),
                 Code::corrupt, {"16 bytes but the inventory says 18446744069414584320", "u.bin"});
    }
    RemoveTree(dir);
  }

  // =========================================================================
  // I. Lineage: stale generations, broken chains, substituted cuts (forged)
  // =========================================================================
  const auto forge_epoch = [](const std::string& d, const char* cut, const std::string& key,
                              const std::string& value, const ForgeOptions& options) {
    EditFile(d + "/" + cut + "/epoch.txt", [&](std::string t) { return SetValue(std::move(t), key, value); });
    return ForgeSealTree(d, options);
  };
  lab.Forged("lineage.stale_generation", [&](const std::string& d) {
               return forge_epoch(d, kCut2, "generation", "105", ForgeOptions());
             }, Code::generation_conflict, {"generation", "file: epochs/0000000002/epoch.txt", "cut: 2"});
  lab.Forged("lineage.replayed_generation", [&](const std::string& d) {
               return forge_epoch(d, kCut2, "generation", "110", ForgeOptions());
             }, Code::generation_conflict, {"generation", "cut: 2"});
  lab.Forged("lineage.time_not_increasing", [&](const std::string& d) {
               return forge_epoch(d, kCut2, "elapsed_s", "10", ForgeOptions());
             }, Code::generation_conflict, {"elapsed time", "cut: 2"});
  lab.Forged("lineage.time_going_backwards", [&](const std::string& d) {
               return forge_epoch(d, kCut1, "elapsed_s", "-5", ForgeOptions());
             }, Code::generation_conflict, {"elapsed time", "cut: 1"});
  lab.Forged("lineage.accepted_steps_not_increasing", [&](const std::string& d) {
               return forge_epoch(d, kCut2, "accepted_steps", "10", ForgeOptions());
             }, Code::generation_conflict, {"accepted step", "cut: 2"});
  lab.Forged("lineage.other_origin", [&](const std::string& d) {
               return forge_epoch(d, kCut1, "origin", "elsewhere", ForgeOptions());
             }, Code::generation_conflict, {"origin", "cut: 1"});
  {
    ForgeOptions keep_chain;
    keep_chain.rechain = false;
    lab.Forged("lineage.broken_predecessor_digest", [&](const std::string& d) {
                 const std::string digest0 = ForgeRowsDigest(ForgeLoadIndex(d), "epochs/0000000000/");
                 return forge_epoch(d, kCut2, "predecessor_digest", digest0, keep_chain);
               }, Code::generation_conflict, {"predecessor digest", "file: epochs/0000000002/epoch.txt", "cut: 2"});
    lab.Forged("lineage.zero_predecessor_in_later_cut", [&](const std::string& d) {
                 return forge_epoch(d, kCut1, "predecessor_digest", ForgeZeroDigest(), keep_chain);
               }, Code::generation_conflict, {"predecessor digest", "cut: 1"});
    ForgeOptions bad_first;
    bad_first.first_predecessor = std::string(64, 'e');
    lab.Forged("lineage.first_cut_with_predecessor", [&](const std::string& d) { return ForgeSealTree(d, bad_first); },
               Code::generation_conflict, {"zero digest", "cut: 0"});
    lab.Forged("lineage.cut_for_other_grid", [&](const std::string& d) {
                 ForgeOptions options;
                 options.fix_grid_digest = false;
                 return forge_epoch(d, kCut1, "grid_digest", std::string(64, 'd'), options);
               }, Code::generation_conflict, {"grid", "file: epochs/0000000001/epoch.txt", "cut: 1"});
  }
  lab.Forged("lineage.ordinal_does_not_match_directory", [&](const std::string& d) {
               return forge_epoch(d, kCut1, "ordinal", "2", ForgeOptions());
             }, Code::generation_conflict, {"ordinal", "cut: 1"});
  // A stale cut replayed as the newest one: the files of cut 1 copied into
  // the directory of cut 2.
  const auto replay_cut1_as_cut2 = [](const std::string& d) {
    RemoveTree(d + "/" + kCut2);
    std::error_code ec;
    fs::copy(d + "/" + kCut1, d + "/" + kCut2, fs::copy_options::recursive, ec);
    std::vector<ForgeRow> rows;
    for (const ForgeRow& row : ForgeLoadIndex(d)) {
      if (row.path.compare(0, std::strlen(kCut2), kCut2) != 0) rows.push_back(row);
    }
    const std::vector<ForgeRow> all = rows;
    for (const ForgeRow& row : all) {
      if (row.path.compare(0, std::strlen(kCut1), kCut1) == 0) {
        ForgeRow copy = row;
        copy.path = kCut2 + row.path.substr(std::strlen(kCut1));
        rows.push_back(copy);
      }
    }
    std::sort(rows.begin(), rows.end(), [](const ForgeRow& a, const ForgeRow& b) { return a.path < b.path; });
    return rows;
  };
  lab.Raw("lineage.replayed_stale_cut_raw", [&](const std::string& d) { replay_cut1_as_cut2(d); }, Code::corrupt,
          {"epochs/0000000002"});
  lab.Forged("lineage.replayed_stale_cut", [&](const std::string& d) {
               ForgeOptions options;
               options.rechain = false;
               options.fix_grid_digest = false;
               return ForgeSeal(d, replay_cut1_as_cut2(d), options);
             }, Code::generation_conflict, {"ordinal 1", "directory of cut 2", "cut: 2"});
  lab.Forged("lineage.replayed_stale_cut_renumbered", [&](const std::string& d) {
               std::vector<ForgeRow> rows = replay_cut1_as_cut2(d);
               EditFile(d + "/" + kCut2 + "/epoch.txt", [](std::string t) { return SetValue(std::move(t), "ordinal", "2"); });
               return ForgeSeal(d, rows, ForgeOptions());
             }, Code::generation_conflict, {"cut: 2"});
  // A cut substituted from another series of the same shape.
  const auto substitute_cut1 = [&](const std::string& d) {
    RemoveTree(d + "/" + kCut1);
    std::error_code ec;
    fs::copy(other + "/" + kCut1, d + "/" + kCut1, fs::copy_options::recursive, ec);
  };
  // (Detected by a size or by a hash, whichever differs first.)
  lab.Raw("substituted.cut_raw", substitute_cut1, Code::corrupt, {"file: epochs/0000000001/", "cut: 1"});
  lab.Forged("substituted.cut_rows_rehashed", [&](const std::string& d) {
               substitute_cut1(d);
               ForgeOptions options;
               options.rechain = false;
               options.fix_grid_digest = false;
               return ForgeSealTree(d, options);
             }, Code::generation_conflict, {"grid", "file: epochs/0000000001/epoch.txt", "cut: 1"});
  lab.Forged("substituted.cut_grid_digest_rewritten", [&](const std::string& d) {
               substitute_cut1(d);
               ForgeOptions options;
               options.rechain = false;
               return ForgeSealTree(d, options);
             }, Code::generation_conflict, {"predecessor digest"});
  // With grid digest AND chain rewritten the result is a self-consistent
  // archive of its own; the out-of-band identity is what refuses it.
  lab.ValidForgery("substituted.cut_fully_rewritten", [&](const std::string& d) {
    substitute_cut1(d);
    return ForgeSealTree(d);
  });
  lab.Raw("substituted.grid_raw", [&](const std::string& d) {
            std::error_code ec;
            fs::copy_file(other + "/grid/r_face_m.bin", d + "/grid/r_face_m.bin", fs::copy_options::overwrite_existing, ec);
          }, Code::corrupt, {"SHA-256 mismatch", "grid/r_face_m.bin"});
  lab.Forged("substituted.grid_rows_rehashed", [&](const std::string& d) {
               std::error_code ec;
               fs::copy_file(other + "/grid/r_face_m.bin", d + "/grid/r_face_m.bin",
                             fs::copy_options::overwrite_existing, ec);
               ForgeOptions options;
               options.fix_grid_digest = false;
               options.rechain = false;
               return ForgeSealTree(d, options);
             }, Code::generation_conflict, {"grid", "cut: 0"});
  lab.Raw("substituted.swapped_cut_directories", [](const std::string& d) {
            std::error_code ec;
            fs::rename(d + "/" + kCut1, d + "/epochs/tmp", ec);
            fs::rename(d + "/" + kCut2, d + "/" + kCut1, ec);
            fs::rename(d + "/epochs/tmp", d + "/" + kCut2, ec);
          }, Code::corrupt, {"epochs/000000000"});
  lab.Raw("substituted.whole_archive", [&](const std::string& d) {
            RemoveTree(d);
            CopyTree(other, d);
          }, Code::generation_conflict, {"expected digest", other_identity});
  // Root fields that contradict the content.
  lab.Forged("root.coverage_not_span_of_cuts", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "coverage_end_s", "30"); });
             }, Code::corrupt, {"coverage", "file: series.txt"});
  lab.Forged("root.fewer_cuts_declared", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "cuts", "2"); });
             }, Code::corrupt, {"cut 2"});
  lab.Forged("root.more_cuts_declared", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "cuts", "4"); });
             }, Code::corrupt, {"cut 3", "missing"});
  lab.Forged("root.other_dimensions", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "dimensions", "2 3"); });
             }, Code::corrupt, {"requires array"});
  lab.Forged("root.more_tags_than_arrays", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "tag_names", "ejecta sheath"); });
             }, Code::corrupt, {"tag_mass_1.bin", "missing"});
  lab.Forged("root.wrong_config_digest", [&](const std::string& d) {
               return forge_root(d, [](std::string t) {
                 return SetValue(std::move(t), "config_digest", std::string(64, 'a'));
               });
             }, Code::corrupt, {"config_digest", "config.txt"});
  lab.Forged("root.wrong_index_digest", [&](const std::string& d) {
               return forge_root(d, [](std::string t) {
                 return SetValue(std::move(t), "index_digest", std::string(64, 'a'));
               });
             }, Code::corrupt, {"index_digest", "index.tsv"});
  lab.Forged("root.triad_not_orthonormal", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "triad", "1 0 0 0 1 0 0 0 2"); });
             }, Code::corrupt, {"triad", "file: series.txt"});
  lab.Forged("root.gamma_not_above_one", [&](const std::string& d) {
               return forge_root(d, [](std::string t) { return SetValue(std::move(t), "gamma", "1"); });
             }, Code::nonphysical, {"gamma", "file: series.txt"});

  // =========================================================================
  // J. Not a published archive
  // =========================================================================
  lab.Raw("unsealed.no_seal_record", [](const std::string& d) { RemoveTree(d + "/SEALED"); }, Code::invalid_input,
          {"SEALED", "not a published archive"});
  lab.Raw("unsealed.seal_is_a_directory", [](const std::string& d) {
            RemoveTree(d + "/SEALED");
            std::error_code ec;
            fs::create_directory(d + "/SEALED", ec);
          }, Code::corrupt, {"SEALED"});
  {
    // A complete, sealed tree under a writer's in-progress name is still
    // refused: the name says that publication did not happen.
    const std::string partial = lab.scratch + "/series" + kInProgressInfix + "0123456789abcdef";
    CopyTree(lab.pristine, partial);
    lab.Refuse("unsealed.in_progress_directory_name", lab.Open(partial, lab.identity), Code::invalid_input,
               {"in-progress directory", "not a published archive"});
    RemoveTree(partial);
    const std::string empty = lab.scratch + "/empty";
    FreshDirectory(empty);
    lab.Refuse("unsealed.empty_directory", lab.Open(empty, lab.identity), Code::invalid_input,
               {"SEALED", "not a published archive"});
    // What an interrupted writer leaves at most: payload without seal/index.
    CopyTree(lab.pristine, empty);
    RemoveTree(empty + "/SEALED");
    RemoveTree(empty + "/series.txt");
    RemoveTree(empty + "/index.tsv");
    lab.Refuse("unsealed.payload_without_index_and_seal", lab.Open(empty, lab.identity), Code::invalid_input,
               {"not a published archive"});
    RemoveTree(empty);
    lab.Refuse("unsealed.directory_does_not_exist", lab.Open(lab.scratch + "/nowhere", lab.identity),
               Code::io_failure, {"cannot examine the directory"});
    lab.Refuse("unsealed.path_is_a_file", lab.Open(lab.pristine + "/series.txt", lab.identity), Code::invalid_input,
               {"not a directory"});
    lab.Refuse("unsealed.empty_path", lab.Open("", lab.identity), Code::invalid_input, {"empty directory name"});
  }
  if (::geteuid() != 0) {
    lab.Raw("io.unreadable_record", [](const std::string& d) {
              ::chmod((d + "/" + kCut1 + "/epoch.txt").c_str(), 0000);
            }, Code::io_failure, {"epochs/0000000001/epoch.txt"});
  } else {
    std::printf("SKIP io.unreadable_record | running as root: permissions cannot deny access\n");
  }

  // =========================================================================
  // K. Content rules under a valid seal (forged)
  // =========================================================================
  {
    // NaN in a conserved array: little-endian quiet NaN 0x7ff8000000000000
    // written over element 2 of mass of cut 1.
    const std::string dir = lab.Copy();
    EditFile(dir + "/" + cut1_mass, [](std::string bytes) {
      const unsigned char nan[8] = {0, 0, 0, 0, 0, 0, 0xf8, 0x7f};
      for (int b = 0; b < 8; ++b) bytes[16 + static_cast<std::size_t>(b)] = static_cast<char>(nan[b]);
      return bytes;
    });
    EditFile(dir + "/" + kCut2 + "/region.bin", [](std::string bytes) {
      bytes[3] = 9;  // not a region code
      return bytes;
    });
    EditFile(dir + "/" + kCut2 + "/etot.bin", [](std::string bytes) {
      const unsigned char inf[8] = {0, 0, 0, 0, 0, 0, 0xf0, 0x7f};  // +infinity
      for (int b = 0; b < 8; ++b) bytes[static_cast<std::size_t>(b)] = static_cast<char>(inf[b]);
      return bytes;
    });
    EditFile(dir + "/epochs/0000000000/ledger.tsv", [](std::string t) { return t + "ragged\n"; });
    EditFile(dir + "/tracks/surfaces.tsv", CrLf);
    const std::string forged = ForgeSealTree(dir);
    Result<Series> series = lab.Open(dir, forged);
    if (check.Accepted("content [archive opens under the forged identity]", series)) {
      Result<Window> window = series.value().Cover(0.0, 20.0, Uses());
      if (window.ok()) {
        lab.Refuse("content.nan_in_array", window.value().Read(1, "mass"), Code::nonphysical,
                   {"element 2", "file: epochs/0000000001/mass.bin", "cut: 1"});
        lab.Refuse("content.infinity_in_array", window.value().Read(2, "etot"), Code::nonphysical,
                   {"element 0", "file: epochs/0000000002/etot.bin"});
        lab.Refuse("content.unknown_region_code", window.value().Read(2, "region"), Code::corrupt,
                   {"code 9", "file: epochs/0000000002/region.bin"});
        lab.Refuse("content.ragged_ledger", window.value().Ledger(0), Code::corrupt,
                   {"fields", "file: epochs/0000000000/ledger.tsv"});
      }
      lab.Refuse("content.crlf_track_table", series.value().bundle().ReadText("tracks/surfaces.tsv"), Code::corrupt,
                 {"carriage return", "file: tracks/surfaces.tsv"});
      const Result<VerifyReport> all = series.value().VerifyAll(VerifyOptions());
      check.True("content [verify-all refuses]", !all.ok(), "verify-all fails on the planted content");
    }
    lab.Refuse("content [genuine digest]", lab.Open(dir, lab.identity), Code::generation_conflict,
               {"expected digest"});
    RemoveTree(dir);
  }
  lab.Forged("content.radii_not_increasing", [&](const std::string& d) {
               EditFile(d + "/grid/r_face_m.bin", [](std::string bytes) {
                 for (int b = 0; b < 8; ++b) std::swap(bytes[8 + static_cast<std::size_t>(b)], bytes[16 + static_cast<std::size_t>(b)]);
                 return bytes;
               });
               return ForgeSealTree(d);
             }, Code::nonphysical, {"strictly increasing", "grid"});
  lab.Forged("content.theta_beyond_pi", [&](const std::string& d) {
               EditFile(d + "/grid/theta_face_rad.bin", [](std::string bytes) {
                 const unsigned char four[8] = {0, 0, 0, 0, 0, 0, 0x10, 0x40};  // 4.0 rad
                 for (int b = 0; b < 8; ++b) bytes[16 + static_cast<std::size_t>(b)] = static_cast<char>(four[b]);
                 return bytes;
               });
               return ForgeSealTree(d);
             }, Code::nonphysical, {"theta_face_rad", "grid"});
  lab.Forged("content.zero_minimum_density", [&](const std::string& d) {
               return forge_epoch(d, kCut1, "min_rho_kg_m3", "0", ForgeOptions());
             }, Code::nonphysical, {"min_rho_kg_m3", "cut: 1"});
  lab.Forged("content.negative_minimum_pressure", [&](const std::string& d) {
               return forge_epoch(d, kCut1, "min_p_Pa", "-1", ForgeOptions());
             }, Code::nonphysical, {"min_p_Pa", "cut: 1"});

  // The reader never wrote: the pristine archives are byte-identical.
  check.Equal("reader.never_modifies_the_archive", TreeDigest(lab.pristine), pristine_tree);
  {
    std::string joined;
    for (const std::string& name : ListNames(lab.scratch)) joined += name + " ";
    check.Equal("scratch.no_stray_entries", joined, "other pristine ");
  }
  RemoveTree(lab.scratch);
  return check.Finish(kProgram);
}
