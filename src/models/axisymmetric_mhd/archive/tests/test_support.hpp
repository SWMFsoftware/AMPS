// tests/test_support.hpp -- helpers shared by the archive test programs.
//
// Header-only and free of any dependency on the reader or the writer, so
// that the reader-only test can include it.  It uses the library's SHA-256
// (verified separately by test_sha256.cpp against the FIPS 180-4 vectors)
// and status.hpp.
//
// Reporting contract of every archive test program:
//   one line per check   PASS|FAIL <name> | measured: <...> | expected: <...>
//   a final line         SUMMARY <program>: PASS=<n> FAIL=<m>
//   exit status 0 when FAIL=0, otherwise 1 (2 for a usage error).
#pragma once

#include <poll.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "amps_mhd/sha256.hpp"
#include "amps_mhd/status.hpp"

namespace amhd_archive_test {

namespace fs = std::filesystem;

// ---------------------------------------------------------------------------
// Check bookkeeping
// ---------------------------------------------------------------------------
struct Checker {
  int pass = 0;
  int fail = 0;

  void Report(const std::string& name, bool ok, const std::string& measured,
              const std::string& expected) {
    std::printf("%s %s | measured: %s | expected: %s\n", ok ? "PASS" : "FAIL", name.c_str(),
                measured.c_str(), expected.c_str());
    ++(ok ? pass : fail);
  }

  // A check on a plain condition.
  void True(const std::string& name, bool ok, const std::string& what) {
    Report(name, ok, ok ? "true" : "false", what);
  }

  // Equality of two strings (digests, file contents, messages).
  void Equal(const std::string& name, const std::string& measured, const std::string& expected) {
    Report(name, measured == expected, Shorten(measured), Shorten(expected));
  }

  // The operation must have been REFUSED with exactly `code`, and the error
  // text must contain every string of `needles` (what is wrong and where).
  void Refused(const std::string& name, bool ok, const AMPS::MHD::Error* error, AMPS::MHD::Code code,
               const std::vector<std::string>& needles) {
    std::string expected = std::string("refusal with ") + AMPS::MHD::CodeName(code);
    for (const std::string& needle : needles) expected += " naming '" + needle + "'";
    if (ok || error == nullptr) {
      Report(name, false, "ACCEPTED (no error)", expected);
      return;
    }
    bool good = error->code == code;
    const std::string text = error->Describe();
    for (const std::string& needle : needles) {
      if (text.find(needle) == std::string::npos) good = false;
    }
    Report(name, good, text, expected);
  }
  template <class T>
  void Refused(const std::string& name, const AMPS::MHD::Result<T>& result, AMPS::MHD::Code code,
               const std::vector<std::string>& needles = {}) {
    Refused(name, result.ok(), result.ok() ? nullptr : &result.error(), code, needles);
  }
  void Refused(const std::string& name, const AMPS::MHD::Status& status, AMPS::MHD::Code code,
               const std::vector<std::string>& needles = {}) {
    Refused(name, status.ok(), status.ok() ? nullptr : &status.error(), code, needles);
  }

  // The operation must have succeeded.
  template <class T>
  bool Accepted(const std::string& name, const AMPS::MHD::Result<T>& result) {
    Report(name, result.ok(), result.ok() ? "ok" : result.error().Describe(), "ok");
    return result.ok();
  }
  bool Accepted(const std::string& name, const AMPS::MHD::Status& status) {
    Report(name, status.ok(), status.ok() ? "ok" : status.error().Describe(), "ok");
    return status.ok();
  }

  int Finish(const char* program) const {
    std::printf("SUMMARY %s: PASS=%d FAIL=%d\n", program, pass, fail);
    return fail == 0 ? 0 : 1;
  }

  static std::string Shorten(const std::string& text) {
    std::string out;
    for (unsigned char c : text) {
      if (out.size() >= 160) {
        out += "...";
        break;
      }
      if (c >= 0x20 && c < 0x7f) {
        out.push_back(static_cast<char>(c));
      } else {
        char buf[8];
        std::snprintf(buf, sizeof buf, "\\x%02x", static_cast<unsigned>(c));
        out += buf;
      }
    }
    return out;
  }
};

// ---------------------------------------------------------------------------
// Command line: --name value pairs only
// ---------------------------------------------------------------------------
// Returns false (after printing a usage message) on an unknown or repeated
// option or a missing value.  `values[i]` receives the value of `names[i]`.
inline bool ParseArgs(int argc, char** argv, const std::vector<std::string>& names,
                      std::vector<std::string>* values) {
  values->assign(names.size(), std::string());
  std::vector<bool> seen(names.size(), false);
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    const auto at = std::find(names.begin(), names.end(), arg);
    if (at == names.end() || i + 1 >= argc || seen[static_cast<std::size_t>(at - names.begin())]) {
      std::fprintf(stderr, "usage error at '%s'; options:", arg.c_str());
      for (const std::string& name : names) std::fprintf(stderr, " %s <value>", name.c_str());
      std::fprintf(stderr, "\n");
      return false;
    }
    const std::size_t k = static_cast<std::size_t>(at - names.begin());
    seen[k] = true;
    (*values)[k] = argv[++i];
  }
  for (std::size_t k = 0; k < names.size(); ++k) {
    if (!seen[k]) {
      std::fprintf(stderr, "missing option %s <value>\n", names[k].c_str());
      return false;
    }
  }
  return true;
}

// ---------------------------------------------------------------------------
// Files (test side only; none of this is library code)
// ---------------------------------------------------------------------------
inline std::string ReadFile(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream out;
  out << in.rdbuf();
  return out.str();
}

inline bool WriteFile(const std::string& path, const std::string& bytes) {
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
  out.close();
  return static_cast<bool>(out);
}

// Remove a tree, restoring write permission on directories first so that a
// test that removed permissions cannot leave debris.
inline void RemoveTree(const std::string& path) {
  std::error_code ec;
  if (!fs::exists(fs::symlink_status(path, ec))) return;
  if (fs::is_directory(fs::symlink_status(path, ec))) {
    fs::permissions(path, fs::perms::owner_all, fs::perm_options::add, ec);
    for (fs::recursive_directory_iterator it(path, fs::directory_options::skip_permission_denied, ec), end;
         !ec && it != end; it.increment(ec)) {
      if (it->is_directory(ec) && !it->is_symlink(ec)) {
        fs::permissions(it->path(), fs::perms::owner_all, fs::perm_options::add, ec);
      }
    }
  }
  fs::remove_all(path, ec);
}

// A fresh empty directory.
inline bool FreshDirectory(const std::string& path) {
  RemoveTree(path);
  std::error_code ec;
  fs::create_directories(path, ec);
  return !ec && fs::is_directory(path, ec);
}

// Recursive copy that keeps symbolic links as links.
inline bool CopyTree(const std::string& from, const std::string& to) {
  RemoveTree(to);
  std::error_code ec;
  fs::copy(from, to, fs::copy_options::recursive | fs::copy_options::copy_symlinks, ec);
  return !ec;
}

// Digest of a whole tree: every entry's relative path, type, and for regular
// files the size and SHA-256 of the content, for links the target.  Two
// trees with the same digest are byte-identical in names and contents.
inline std::string TreeDigest(const std::string& root) {
  std::vector<std::string> lines;
  std::error_code ec;
  for (fs::recursive_directory_iterator it(root, ec), end; !ec && it != end; it.increment(ec)) {
    const std::string rel = fs::relative(it->path(), root, ec).generic_string();
    const fs::file_status status = it->symlink_status(ec);
    if (fs::is_symlink(status)) {
      lines.push_back("L " + rel + " -> " + fs::read_symlink(it->path(), ec).generic_string());
    } else if (fs::is_directory(status)) {
      lines.push_back("D " + rel);
    } else if (fs::is_regular_file(status)) {
      const std::string bytes = ReadFile(it->path().string());
      lines.push_back("F " + rel + " " + std::to_string(bytes.size()) + " " + AMPS::MHD::Sha256Hex(bytes));
    } else {
      lines.push_back("O " + rel);
    }
  }
  std::sort(lines.begin(), lines.end());
  std::string all;
  for (const std::string& line : lines) all += line + "\n";
  return AMPS::MHD::Sha256Hex(all);
}

// Names in `directory` (not recursive), sorted.
inline std::vector<std::string> ListNames(const std::string& directory) {
  std::vector<std::string> names;
  std::error_code ec;
  for (fs::directory_iterator it(directory, ec), end; !ec && it != end; it.increment(ec)) {
    names.push_back(it->path().filename().string());
  }
  std::sort(names.begin(), names.end());
  return names;
}

// Flip one bit of one byte of a file (single-byte corruption).
inline bool FlipByte(const std::string& path, std::size_t offset) {
  std::string bytes = ReadFile(path);
  if (offset >= bytes.size()) return false;
  bytes[offset] = static_cast<char>(static_cast<unsigned char>(bytes[offset]) ^ 0x01u);
  return WriteFile(path, bytes);
}

// 64-bit pattern of a double, for bit-for-bit comparisons.
inline std::uint64_t Bits(double value) {
  std::uint64_t bits = 0;
  std::memcpy(&bits, &value, sizeof bits);
  return bits;
}

inline std::string Num(double value) {
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.17g", value);
  return buf;
}

// ---------------------------------------------------------------------------
// Run a program directly (no shell) and capture its output.
// ---------------------------------------------------------------------------
struct ProgramResult {
  int status = -1;   // exit status, or -1 if it did not exit normally
  std::string out;   // standard output
  std::string err;   // standard error
};

inline ProgramResult RunProgram(const std::vector<std::string>& argv) {
  ProgramResult result;
  int out_pipe[2], err_pipe[2];
  if (::pipe(out_pipe) != 0) return result;
  if (::pipe(err_pipe) != 0) {
    ::close(out_pipe[0]);
    ::close(out_pipe[1]);
    return result;
  }
  std::fflush(stdout);
  std::fflush(stderr);
  const pid_t pid = ::fork();
  if (pid < 0) {
    for (int fd : {out_pipe[0], out_pipe[1], err_pipe[0], err_pipe[1]}) ::close(fd);
    return result;
  }
  if (pid == 0) {
    ::dup2(out_pipe[1], 1);
    ::dup2(err_pipe[1], 2);
    for (int fd : {out_pipe[0], out_pipe[1], err_pipe[0], err_pipe[1]}) ::close(fd);
    std::vector<char*> args;
    for (const std::string& arg : argv) args.push_back(const_cast<char*>(arg.c_str()));
    args.push_back(nullptr);
    ::execv(args[0], args.data());
    ::_exit(127);
  }
  ::close(out_pipe[1]);
  ::close(err_pipe[1]);
  struct pollfd fds[2] = {{out_pipe[0], POLLIN, 0}, {err_pipe[0], POLLIN, 0}};
  std::string* sinks[2] = {&result.out, &result.err};
  int open_ends = 2;
  while (open_ends > 0) {
    if (::poll(fds, 2, -1) < 0) break;
    for (int k = 0; k < 2; ++k) {
      if (fds[k].fd < 0 || (fds[k].revents & (POLLIN | POLLHUP | POLLERR)) == 0) continue;
      char buffer[4096];
      const ssize_t got = ::read(fds[k].fd, buffer, sizeof buffer);
      if (got > 0) {
        sinks[k]->append(buffer, static_cast<std::size_t>(got));
      } else {
        ::close(fds[k].fd);
        fds[k].fd = -1;
        --open_ends;
      }
    }
  }
  for (int k = 0; k < 2; ++k) {
    if (fds[k].fd >= 0) ::close(fds[k].fd);
  }
  int status = 0;
  if (::waitpid(pid, &status, 0) == pid && WIFEXITED(status)) result.status = WEXITSTATUS(status);
  return result;
}

}  // namespace amhd_archive_test
