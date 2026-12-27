// tests/forge.hpp -- an INDEPENDENT forger of `amhd-series-1` archives for
// the negative tests.
//
// Purpose.  A single flipped byte is caught by a hash; that says nothing
// about whether the reader enforces the format RULES.  To test a rule, the
// forbidden content must be presented inside an archive whose every hash,
// digest and seal is consistent, i.e. the work of someone who can rewrite
// the whole directory but does not hold the digest recorded out of band.
// This header builds such archives.
//
// Independence.  Nothing here calls the codec, the writer or the reader: the
// file names, the row text, the cut digest, the grid digest, the index
// digest and the seal are re-implemented from the format description (README,
// proposal C1/C2) on plain strings, using only the SHA-256 function.  The
// test `forge.no_op_on_pristine_archive` shows that re-deriving every digest
// of an untouched writer-made archive reproduces the archive byte for byte,
// which checks the writer's digests against this second implementation.
#pragma once

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <vector>

#include "amps_mhd/sha256.hpp"
#include "test_support.hpp"

namespace amhd_archive_test {

// One index row as seven strings (nothing is interpreted).
struct ForgeRow {
  std::string path, kind, dtype, shape, unit, bytes, sha256;
  std::string Line() const {
    return path + "\t" + kind + "\t" + dtype + "\t" + shape + "\t" + unit + "\t" + bytes + "\t" + sha256 + "\n";
  }
};

inline const char* ForgeHeader() { return "path\tkind\tdtype\tshape\tunit\tbytes\tsha256\n"; }
inline const char* ForgeZeroDigest() {
  return "0000000000000000000000000000000000000000000000000000000000000000";
}

inline std::string ForgeCutDirectory(std::uint64_t ordinal) {
  char buf[32];
  std::snprintf(buf, sizeof buf, "epochs/%010llu", static_cast<unsigned long long>(ordinal));
  return buf;
}

inline std::vector<std::string> ForgeSplit(const std::string& text, char separator) {
  std::vector<std::string> parts;
  std::size_t begin = 0;
  for (;;) {
    const std::size_t end = text.find(separator, begin);
    if (end == std::string::npos) {
      parts.push_back(text.substr(begin));
      return parts;
    }
    parts.push_back(text.substr(begin, end - begin));
    begin = end + 1;
  }
}

// Rows of <dir>/index.tsv (the header line is dropped).
inline std::vector<ForgeRow> ForgeLoadIndex(const std::string& dir) {
  std::vector<ForgeRow> rows;
  std::vector<std::string> lines = ForgeSplit(ReadFile(dir + "/index.tsv"), '\n');
  for (std::size_t k = 1; k < lines.size(); ++k) {
    if (lines[k].empty()) continue;
    const std::vector<std::string> f = ForgeSplit(lines[k], '\t');
    if (f.size() != 7) continue;
    rows.push_back(ForgeRow{f[0], f[1], f[2], f[3], f[4], f[5], f[6]});
  }
  return rows;
}

inline std::string ForgeIndexText(const std::vector<ForgeRow>& rows) {
  std::string text = ForgeHeader();
  for (const ForgeRow& row : rows) text += row.Line();
  return text;
}

inline ForgeRow* ForgeFind(std::vector<ForgeRow>* rows, const std::string& path) {
  for (ForgeRow& row : *rows) {
    if (row.path == path) return &row;
  }
  return nullptr;
}

// Value of `key` in a key=value file ("" when absent).
inline std::string ForgeGetMeta(const std::string& file, const std::string& key) {
  for (const std::string& line : ForgeSplit(ReadFile(file), '\n')) {
    if (line.compare(0, key.size() + 1, key + "=") == 0) return line.substr(key.size() + 1);
  }
  return std::string();
}

// Replace the value of `key`; false when the key is absent.
inline bool ForgeSetMeta(const std::string& file, const std::string& key, const std::string& value) {
  std::string text = ReadFile(file);
  std::size_t at = text.compare(0, key.size() + 1, key + "=") == 0 ? 0 : text.find("\n" + key + "=");
  if (at == std::string::npos) return false;
  if (at != 0) ++at;
  const std::size_t end = text.find('\n', at);
  if (end == std::string::npos) return false;
  text.replace(at, end - at, key + "=" + value);
  return WriteFile(file, text);
}

// Remove the line of `key`; false when the key is absent.
inline bool ForgeDropMeta(const std::string& file, const std::string& key) {
  std::string text = ReadFile(file);
  std::size_t at = text.compare(0, key.size() + 1, key + "=") == 0 ? 0 : text.find("\n" + key + "=");
  if (at == std::string::npos) return false;
  if (at != 0) ++at;
  const std::size_t end = text.find('\n', at);
  if (end == std::string::npos) return false;
  text.erase(at, end - at + 1);
  return WriteFile(file, text);
}

// Set bytes and sha256 of one row from the file on disk (if it is a regular
// file; otherwise the row is left alone).
inline void ForgeRehashRow(const std::string& dir, ForgeRow* row) {
  namespace fs = std::filesystem;
  std::error_code ec;
  const fs::path file = fs::path(dir) / row->path;
  if (!fs::is_regular_file(fs::symlink_status(file, ec))) return;
  const std::string bytes = ReadFile(file.string());
  row->bytes = std::to_string(bytes.size());
  row->sha256 = AMPS::MHD::Sha256Hex(bytes);
}

// SHA-256 over the row lines (with their LF) whose path starts with `prefix`.
inline std::string ForgeRowsDigest(const std::vector<ForgeRow>& rows, const std::string& prefix) {
  std::string text;
  for (const ForgeRow& row : rows) {
    if (row.path.compare(0, prefix.size(), prefix) == 0) text += row.Line();
  }
  return AMPS::MHD::Sha256Hex(text);
}

// What ForgeSeal re-derives.  Everything defaults to "make it consistent".
struct ForgeOptions {
  bool rehash_rows = true;      // bytes + sha256 of every row from the files
  bool fix_grid_digest = true;  // epoch.txt grid_digest := digest of the grid/ rows
  bool rechain = true;          // epoch.txt predecessor_digest := digest of the previous cut
  bool fix_config_digest = true;  // series.txt config_digest := row hash of config.txt
  std::uint64_t cuts = 0;       // number of cut directories to visit (0: read `cuts` of series.txt)
  // epoch.txt of this cut is not edited by the forge (its digests are taken
  // as they are); used when the test planted malformed text there.
  std::int64_t untouched_cut = -1;
  // predecessor_digest given to cut 0 when rechaining (C2: the zero digest).
  std::string first_predecessor = "0000000000000000000000000000000000000000000000000000000000000000";
};

// Re-derive the digests of `rows` and of the archive in `dir`, write
// index.tsv, series.txt (index_digest) and SEALED, and return the new
// identity.  `rows` is written exactly as given (order, duplicates and all),
// so a test can present a forbidden inventory with a valid seal.
inline std::string ForgeSeal(const std::string& dir, std::vector<ForgeRow> rows,
                             const ForgeOptions& options = ForgeOptions()) {
  namespace fs = std::filesystem;
  std::error_code ec;
  const std::string root = dir + "/series.txt";
  if (options.rehash_rows) {
    for (ForgeRow& row : rows) ForgeRehashRow(dir, &row);
  }
  std::uint64_t cuts = options.cuts;
  if (cuts == 0) cuts = std::strtoull(ForgeGetMeta(root, "cuts").c_str(), nullptr, 10);
  const std::string grid_digest = ForgeRowsDigest(rows, "grid/");
  std::string previous = options.first_predecessor;
  for (std::uint64_t k = 0; k < cuts && k < 100000; ++k) {
    const std::string cut_dir = ForgeCutDirectory(k);
    const std::string epoch = dir + "/" + cut_dir + "/epoch.txt";
    const bool touch = options.untouched_cut < 0 || static_cast<std::uint64_t>(options.untouched_cut) != k;
    if (touch && fs::is_regular_file(fs::symlink_status(epoch, ec))) {
      if (options.fix_grid_digest) ForgeSetMeta(epoch, "grid_digest", grid_digest);
      if (options.rechain) ForgeSetMeta(epoch, "predecessor_digest", previous);
      // An epoch.txt the forge has just rewritten always gets its true hash.
      ForgeRow* row = ForgeFind(&rows, cut_dir + "/epoch.txt");
      if (row != nullptr && (options.fix_grid_digest || options.rechain)) ForgeRehashRow(dir, row);
    }
    previous = ForgeRowsDigest(rows, cut_dir + "/");
  }
  if (options.fix_config_digest) {
    const ForgeRow* config = ForgeFind(&rows, "config.txt");
    if (config != nullptr) ForgeSetMeta(root, "config_digest", config->sha256);
  }
  const std::string index = ForgeIndexText(rows);
  WriteFile(dir + "/index.tsv", index);
  ForgeSetMeta(root, "index_digest", AMPS::MHD::Sha256Hex(index));
  const std::string identity = AMPS::MHD::Sha256Hex(ReadFile(root));
  WriteFile(dir + "/SEALED", identity + "\n");
  return identity;
}

// Re-seal after the files (not the inventory) were edited.
inline std::string ForgeSealTree(const std::string& dir, const ForgeOptions& options = ForgeOptions()) {
  return ForgeSeal(dir, ForgeLoadIndex(dir), options);
}

// Present an arbitrary index text (any bytes) under a valid digest and seal:
// write it verbatim, set index_digest in the root file, seal.  `root_name`
// is series.txt for a series; another name for a generic bundle.
inline std::string ForgeSealIndexText(const std::string& dir, const std::string& root_name,
                                      const std::string& index_text) {
  WriteFile(dir + "/index.tsv", index_text);
  ForgeSetMeta(dir + "/" + root_name, "index_digest", AMPS::MHD::Sha256Hex(index_text));
  const std::string identity = AMPS::MHD::Sha256Hex(ReadFile(dir + "/" + root_name));
  WriteFile(dir + "/SEALED", identity + "\n");
  return identity;
}

// Only the seal: SEALED := SHA-256(series.txt).  For edits of series.txt
// that must not be "repaired" by ForgeSeal.
inline std::string ForgeSealOnly(const std::string& dir) {
  const std::string identity = AMPS::MHD::Sha256Hex(ReadFile(dir + "/series.txt"));
  WriteFile(dir + "/SEALED", identity + "\n");
  return identity;
}

}  // namespace amhd_archive_test
