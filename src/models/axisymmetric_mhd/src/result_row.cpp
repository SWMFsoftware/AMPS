// result_row.cpp -- JSON-lines result rows and the run-directory protocol.
#include "amps_mhd/result_row.hpp"

#include <sys/stat.h>
#include <unistd.h>

#include <cerrno>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>

#include "amps_mhd/sha256.hpp"

namespace AMPS::MHD {

namespace {

std::string Escape(const std::string& s) {
  std::string o;
  o.reserve(s.size() + 2);
  o += '"';
  for (unsigned char c : s) {
    switch (c) {
      case '"': o += "\\\""; break;
      case '\\': o += "\\\\"; break;
      case '\n': o += "\\n"; break;
      case '\r': o += "\\r"; break;
      case '\t': o += "\\t"; break;
      default:
        if (c < 0x20) {
          char buf[8];
          std::snprintf(buf, sizeof buf, "\\u%04x", c);
          o += buf;
        } else {
          o += static_cast<char>(c);
        }
    }
  }
  o += '"';
  return o;
}

std::string Number(double x) {
  if (!std::isfinite(x)) return "null";
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.17g", x);
  return buf;
}

}  // namespace

std::string RowToJson(const ResultRow& r, const std::string& group, const std::string& token,
                      const std::string& exe, const std::string& exe_sha) {
  std::ostringstream o;
  o << "{\"name\":" << Escape(r.name) << ",\"status\":" << Escape(r.status)
    << ",\"reason\":" << Escape(r.reason) << ",\"predecessor\":" << Escape(r.predecessor)
    << ",\"measured\":" << Number(r.measured) << ",\"unit\":" << Escape(r.unit)
    << ",\"threshold\":" << Number(r.threshold) << ",\"comparison\":" << Escape(r.comparison)
    << ",\"oracle\":" << Escape(r.oracle) << ",\"max_location\":" << Escape(r.max_location)
    << ",\"elapsed_s\":" << Number(r.elapsed_s) << ",\"artifacts\":[";
  for (std::size_t i = 0; i < r.artifacts.size(); ++i) o << (i ? "," : "") << Escape(r.artifacts[i]);
  o << "],\"digests\":{";
  for (std::size_t i = 0; i < r.digests.size(); ++i)
    o << (i ? "," : "") << Escape(r.digests[i].first) << ':' << Escape(r.digests[i].second);
  o << "},\"extra\":{";
  for (std::size_t i = 0; i < r.extra.size(); ++i)
    o << (i ? "," : "") << Escape(r.extra[i].first) << ':' << Number(r.extra[i].second);
  o << "},\"group\":" << Escape(group) << ",\"run_token\":" << Escape(token)
    << ",\"executable\":" << Escape(exe) << ",\"executable_sha256\":" << Escape(exe_sha) << '}';
  return o.str();
}

Status MakeDirectories(const std::string& path) {
  if (path.empty()) return MakeError(Code::invalid_input, "MakeDirectories", "empty path");
  std::string partial;
  std::size_t pos = 0;
  while (pos != std::string::npos) {
    pos = path.find('/', pos + 1);
    partial = path.substr(0, pos);
    if (partial.empty()) continue;
    if (::mkdir(partial.c_str(), 0755) != 0 && errno != EEXIST)
      return MakeError(Code::io_failure, "MakeDirectories",
                       "cannot create " + partial + ": " + std::strerror(errno));
  }
  struct stat st;
  if (::stat(path.c_str(), &st) != 0 || !S_ISDIR(st.st_mode))
    return MakeError(Code::io_failure, "MakeDirectories", path + " is not a directory");
  return Status::Ok();
}

Result<std::pair<std::string, std::string>> ExecutableIdentity() {
  char buf[4096];
  const ssize_t n = ::readlink("/proc/self/exe", buf, sizeof buf - 1);
  if (n <= 0) return MakeError(Code::io_failure, "ExecutableIdentity", "readlink /proc/self/exe failed");
  buf[n] = '\0';
  const std::string path(buf);
  std::ifstream in(path, std::ios::binary);
  if (!in) return MakeError(Code::io_failure, "ExecutableIdentity", "cannot read " + path);
  std::ostringstream ss;
  ss << in.rdbuf();
  return std::make_pair(path, Sha256Hex(ss.str()));
}

Result<RunContext> RunContext::Open(const std::string& group_dir, const std::string& group,
                                    const std::string& test_name) {
  RunContext c;
  c.group_dir_ = group_dir;
  c.group_ = group;
  c.test_name_ = test_name;
  std::ifstream t(group_dir + "/token");
  if (!(t >> c.token_) || c.token_.empty())
    return MakeError(Code::io_failure, "RunContext::Open",
                     "missing run token in " + group_dir + " (group setup did not run)");
  auto id = ExecutableIdentity();
  if (!id.ok()) return id.error();
  c.exe_ = id.value().first;
  c.exe_sha_ = id.value().second;
  return c;
}

Status RunContext::Write(const ResultRow& row) {
  Status s = MakeDirectories(group_dir_ + "/rows");
  if (!s.ok()) return s;
  const std::string path = group_dir_ + "/rows/" + test_name_ + ".jsonl";
  std::ofstream out(path, std::ios::app);
  if (!out) return MakeError(Code::io_failure, "RunContext::Write", "cannot open " + path);
  out << RowToJson(row, group_, token_, exe_, exe_sha_) << '\n';
  out.flush();
  if (!out) return MakeError(Code::io_failure, "RunContext::Write", "write failed for " + path);
  written_status_.push_back(row.status);
  written_name_.push_back(row.name);
  return Status::Ok();
}

Result<std::string> RunContext::ArtifactDir() {
  const std::string d = group_dir_ + "/artifacts/" + test_name_;
  Status s = MakeDirectories(d);
  if (!s.ok()) return s.error();
  return d;
}

int RunContext::count(const std::string& status) const {
  int n = 0;
  for (const auto& s : written_status_) n += (s == status);
  return n;
}

std::vector<std::string> RunContext::names(const std::string& status) const {
  std::vector<std::string> out;
  for (std::size_t i = 0; i < written_status_.size(); ++i)
    if (written_status_[i] == status) out.push_back(written_name_[i]);
  return out;
}

}  // namespace AMPS::MHD
