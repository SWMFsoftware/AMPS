// reader.cpp -- implementation of amps_mhd/reader.hpp.
//
// Read-only by construction: the only file-system calls in this file are
// open/openat with O_RDONLY, fstat/fstatat, read, fdopendir/readdir and
// close.  Nothing is ever created, written, renamed or removed (the
// dependency test inspects the object file for such references).
//
// Trust model.  Nothing read from the archive is trusted before it has been
// checked:
//   * every file is opened relative to the archive's directory descriptor,
//     component by component, with O_NOFOLLOW, so a symbolic link anywhere
//     in a path is refused even if it is planted after Open;
//   * a file's size is compared with the format limit and with the inventory
//     BEFORE memory is allocated for it;
//   * a record's SHA-256 is compared with the inventory BEFORE its bytes are
//     parsed, decoded or handed out;
//   * sizes and shapes are multiplied with overflow checks (codec).
#include "amps_mhd/reader.hpp"

#include <dirent.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <limits>
#include <list>
#include <map>
#include <mutex>
#include <set>
#include <system_error>
#include <unordered_map>
#include <utility>

#include "amps_mhd/sha256.hpp"

namespace AMPS::MHD::Archive {

// Private constructor access for Array (declared a friend in reader.hpp).
struct ArrayAccess {
  // Decode `data` (exactly row.bytes little-endian bytes, already
  // hash-checked) into a new immutable Array.
  static std::shared_ptr<Array> Decode(const IndexRow& row, std::uint64_t count,
                                       const std::string& data) {
    auto array = std::make_shared<Array>();
    array->path_ = row.path;
    array->dtype_ = row.dtype;
    array->shape_ = row.shape;
    array->unit_ = row.unit;
    array->count_ = count;
    const std::size_t n = static_cast<std::size_t>(count);
    const unsigned char* in = reinterpret_cast<const unsigned char*>(data.data());
    switch (row.dtype) {
      case DType::f64:
        array->f64_.resize(n);
        DecodeF64(in, n, array->f64_.data());
        break;
      case DType::u64:
        array->u64_.resize(n);
        DecodeU64(in, n, array->u64_.data());
        break;
      case DType::u32:
        array->u32_.resize(n);
        DecodeU32(in, n, array->u32_.data());
        break;
      case DType::u8:
        array->u8_.assign(in, in + n);
        break;
      case DType::utf8:
        break;  // not an array; excluded by the caller
    }
    return array;
  }
  // Untyped pointer to the decoded elements.
  static const void* Data(const Array& array) {
    switch (array.dtype_) {
      case DType::f64: return array.f64_.data();
      case DType::u64: return array.u64_.data();
      case DType::u32: return array.u32_.data();
      case DType::u8: return array.u8_.data();
      case DType::utf8: break;
    }
    return nullptr;
  }
};

namespace {

// ---------------------------------------------------------------------------
// Small helpers
// ---------------------------------------------------------------------------
std::string ErrnoText(int err) { return std::error_code(err, std::generic_category()).message(); }

// Shortest text that identifies a double in messages (never used in files).
std::string Num(double value) {
  Result<std::string> text = FormatF64(value);
  return text.ok() ? text.value() : std::string("non-finite");
}

// Owning file descriptor.
class Fd {
 public:
  Fd() = default;
  explicit Fd(int fd) : fd_(fd) {}
  Fd(const Fd&) = delete;
  Fd& operator=(const Fd&) = delete;
  Fd(Fd&& other) noexcept : fd_(other.fd_) { other.fd_ = -1; }
  Fd& operator=(Fd&& other) noexcept {
    if (this != &other) {
      Reset();
      fd_ = other.fd_;
      other.fd_ = -1;
    }
    return *this;
  }
  ~Fd() { Reset(); }
  int get() const { return fd_; }
  bool valid() const { return fd_ >= 0; }
  int Release() {
    const int fd = fd_;
    fd_ = -1;
    return fd;
  }

 private:
  void Reset() {
    if (fd_ >= 0) ::close(fd_);
    fd_ = -1;
  }
  int fd_ = -1;
};

std::vector<std::string> SplitPath(const std::string& path) {
  std::vector<std::string> parts;
  std::size_t begin = 0;
  for (;;) {
    const std::size_t at = path.find('/', begin);
    if (at == std::string::npos) {
      parts.push_back(path.substr(begin));
      return parts;
    }
    parts.push_back(path.substr(begin, at - begin));
    begin = at + 1;
  }
}

// Cut ordinal of an inventory path `epochs/NNNNNNNNNN/...`, or -1.
std::int64_t CutOfPath(const std::string& path) {
  const std::string prefix = "epochs/";
  if (path.size() < prefix.size() + 11 || path.compare(0, prefix.size(), prefix) != 0) return -1;
  std::int64_t ordinal = 0;
  for (std::size_t i = 0; i < 10; ++i) {
    const char c = path[prefix.size() + i];
    if (c < '0' || c > '9') return -1;
    ordinal = ordinal * 10 + (c - '0');
  }
  return path[prefix.size() + 10] == '/' ? ordinal : -1;
}

Where WhereOf(const std::string& path) {
  Where where;
  where.file = path;
  where.cut = CutOfPath(path);
  return where;
}

// What is requested from the reader, for error messages.
struct Request {
  std::string operation;  // e.g. "Archive::Series::Open"
  std::string requested;  // e.g. "open '/x/run' as amhd-series-1 ..."
};

Error Fail(Code code, const Request& request, const std::string& problem,
           const Where& where = Where()) {
  return MakeArchiveError(code, request.operation, request.requested, problem, where);
}

// ---------------------------------------------------------------------------
// Probing and reading files without following symbolic links
// ---------------------------------------------------------------------------
enum class Presence { regular, missing, symlink, other, error };

struct Probe {
  Presence presence = Presence::error;
  std::uint64_t size = 0;  // valid for Presence::regular
  int err = 0;             // valid for Presence::error
  std::string at;          // the path component that decided the result
};

Presence Classify(const struct stat& st) {
  if (S_ISLNK(st.st_mode)) return Presence::symlink;
  if (S_ISREG(st.st_mode)) return Presence::regular;
  return Presence::other;
}

// Walk the directory components of `relpath` below `root_fd`, never following
// a symbolic link, and lstat the leaf.  On Presence::regular, `*parent` holds
// the leaf's directory (or stays invalid when the leaf is in the root) and
// `*leaf` its name.
Probe ProbePath(int root_fd, const std::string& relpath, Fd* parent, std::string* leaf) {
  Probe probe;
  const std::vector<std::string> parts = SplitPath(relpath);
  Fd current;
  int dir_fd = root_fd;
  std::string walked;
  for (std::size_t i = 0; i + 1 < parts.size(); ++i) {
    walked += (i == 0 ? "" : "/") + parts[i];
    probe.at = walked;
    struct stat st;
    if (::fstatat(dir_fd, parts[i].c_str(), &st, AT_SYMLINK_NOFOLLOW) != 0) {
      probe.presence = errno == ENOENT ? Presence::missing : Presence::error;
      probe.err = errno;
      return probe;
    }
    if (S_ISLNK(st.st_mode)) {
      probe.presence = Presence::symlink;
      return probe;
    }
    if (!S_ISDIR(st.st_mode)) {
      probe.presence = Presence::other;
      return probe;
    }
    const int next = ::openat(dir_fd, parts[i].c_str(), O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC);
    if (next < 0) {
      // ELOOP/ENOTDIR: the component became a link between the two calls.
      probe.presence = (errno == ELOOP || errno == ENOTDIR) ? Presence::symlink : Presence::error;
      probe.err = errno;
      return probe;
    }
    current = Fd(next);
    dir_fd = current.get();
  }
  probe.at = relpath;
  struct stat st;
  if (::fstatat(dir_fd, parts.back().c_str(), &st, AT_SYMLINK_NOFOLLOW) != 0) {
    probe.presence = errno == ENOENT ? Presence::missing : Presence::error;
    probe.err = errno;
    return probe;
  }
  probe.presence = Classify(st);
  if (probe.presence == Presence::regular) {
    probe.size = static_cast<std::uint64_t>(st.st_size);
    if (parent != nullptr) *parent = std::move(current);
    if (leaf != nullptr) *leaf = parts.back();
  }
  return probe;
}

// Turn a probe that is not Presence::regular into an error.
Error ProbeError(const Probe& probe, const Request& request, const std::string& relpath) {
  const Where where = WhereOf(relpath);
  switch (probe.presence) {
    case Presence::missing:
      return Fail(Code::corrupt, request, "file is missing ('" + probe.at + "' does not exist)", where);
    case Presence::symlink:
      return Fail(Code::corrupt, request,
                  "symbolic link in the archive tree at '" + probe.at + "' (links are not allowed)",
                  where);
    case Presence::other:
      // A directory where a file is expected, a file where a directory is
      // expected, or a FIFO, socket or device.
      return Fail(Code::corrupt, request,
                  "'" + probe.at + "' is not the regular file or directory the archive requires here",
                  where);
    case Presence::error:
      return Fail(Code::io_failure, request,
                  "cannot examine '" + probe.at + "': " + ErrnoText(probe.err), where);
    case Presence::regular:
      break;
  }
  return Fail(Code::io_failure, request, "internal: unexpected probe state", where);
}

constexpr std::uint64_t kAnySize = std::numeric_limits<std::uint64_t>::max();

// Read a whole regular file below `root_fd`.  `expected_bytes` (kAnySize: not
// known) and `max_bytes` are enforced on the file's size before allocation.
Result<std::string> ReadFileBytes(int root_fd, const std::string& relpath,
                                  std::uint64_t expected_bytes, std::uint64_t max_bytes,
                                  const Request& request) {
  const Where where = WhereOf(relpath);
  Fd parent;
  std::string leaf;
  const Probe probe = ProbePath(root_fd, relpath, &parent, &leaf);
  if (probe.presence != Presence::regular) return ProbeError(probe, request, relpath);
  if (expected_bytes != kAnySize && probe.size != expected_bytes) {
    return Fail(Code::corrupt, request,
                "file has " + FormatU64(probe.size) + " bytes but the inventory says " +
                    FormatU64(expected_bytes) +
                    (probe.size < expected_bytes ? " (truncated)" : " (over-long)"),
                where);
  }
  if (probe.size > max_bytes) {
    return Fail(Code::corrupt, request,
                "file has " + FormatU64(probe.size) + " bytes, more than the limit of " +
                    FormatU64(max_bytes),
                where);
  }
  if (probe.size > static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max() / 2)) {
    return Fail(Code::unsupported, request, "file does not fit in this host's address space", where);
  }
  // O_NONBLOCK: never hang on a FIFO that replaced the file after the probe.
  const int raw = ::openat(parent.valid() ? parent.get() : root_fd, leaf.c_str(),
                           O_RDONLY | O_NOFOLLOW | O_CLOEXEC | O_NONBLOCK);
  if (raw < 0) {
    const int err = errno;
    if (err == ELOOP) {
      return Fail(Code::corrupt, request, "symbolic link in the archive tree at '" + relpath + "'", where);
    }
    return Fail(err == ENOENT ? Code::corrupt : Code::io_failure, request,
                "cannot open file: " + ErrnoText(err), where);
  }
  Fd fd(raw);
  struct stat st;
  if (::fstat(fd.get(), &st) != 0) {
    return Fail(Code::io_failure, request, "cannot stat open file: " + ErrnoText(errno), where);
  }
  if (!S_ISREG(st.st_mode) || static_cast<std::uint64_t>(st.st_size) != probe.size) {
    return Fail(Code::corrupt, request, "file changed while it was being opened", where);
  }
  std::string bytes(static_cast<std::size_t>(probe.size), '\0');
  std::size_t done = 0;
  while (done < bytes.size()) {
    const ssize_t got = ::read(fd.get(), &bytes[done], bytes.size() - done);
    if (got < 0) {
      if (errno == EINTR) continue;
      return Fail(Code::io_failure, request, "read failed: " + ErrnoText(errno), where);
    }
    if (got == 0) {
      return Fail(Code::corrupt, request, "file ended after " + FormatU64(done) + " of " +
                                              FormatU64(bytes.size()) + " bytes (truncated)", where);
    }
    done += static_cast<std::size_t>(got);
  }
  // The file must end exactly here.
  for (;;) {
    char extra = 0;
    const ssize_t got = ::read(fd.get(), &extra, 1);
    if (got < 0 && errno == EINTR) continue;
    if (got < 0) return Fail(Code::io_failure, request, "read failed: " + ErrnoText(errno), where);
    if (got > 0) return Fail(Code::corrupt, request, "file grew while it was being read", where);
    break;
  }
  return bytes;
}

// ---------------------------------------------------------------------------
// The tree must be exactly the inventory
// ---------------------------------------------------------------------------
struct TreeExpectation {
  std::set<std::string> files;        // inventory paths
  std::set<std::string> directories;  // every directory prefix of an inventory path
  std::set<std::string> root_files;   // root metadata, index.tsv, SEALED
};

// Printable form of a directory entry name (may contain anything).
std::string QuoteName(const std::string& name) {
  std::string out;
  for (unsigned char c : name) {
    if (c >= 0x20 && c < 0x7f) {
      out.push_back(static_cast<char>(c));
    } else {
      out.push_back('?');
    }
  }
  return out;
}

// Recursive walk.  `found` receives the size of every regular file met.
Status WalkTree(int dir_fd, const std::string& prefix, std::size_t depth,
                const TreeExpectation& expect, std::map<std::string, std::uint64_t>* found,
                const Request& request) {
  // A private descriptor for the directory stream (fdopendir takes ownership).
  const int stream_fd = ::openat(dir_fd, ".", O_RDONLY | O_DIRECTORY | O_CLOEXEC);
  if (stream_fd < 0) {
    return Fail(Code::io_failure, request, "cannot list directory: " + ErrnoText(errno),
                WhereOf(prefix.empty() ? "." : prefix));
  }
  DIR* stream = ::fdopendir(stream_fd);
  if (stream == nullptr) {
    const int err = errno;
    ::close(stream_fd);
    return Fail(Code::io_failure, request, "cannot list directory: " + ErrnoText(err),
                WhereOf(prefix.empty() ? "." : prefix));
  }
  Status result;
  for (;;) {
    errno = 0;
    const struct dirent* entry = ::readdir(stream);
    if (entry == nullptr) {
      if (errno != 0) {
        result = Fail(Code::io_failure, request, "cannot list directory: " + ErrnoText(errno),
                      WhereOf(prefix.empty() ? "." : prefix));
      }
      break;
    }
    const std::string name = entry->d_name;
    if (name == "." || name == "..") continue;
    const std::string path = prefix.empty() ? name : prefix + "/" + name;
    const std::string shown = QuoteName(path);
    struct stat st;
    if (::fstatat(stream_fd, name.c_str(), &st, AT_SYMLINK_NOFOLLOW) != 0) {
      result = Fail(Code::io_failure, request, "cannot examine entry: " + ErrnoText(errno),
                    WhereOf(shown));
      break;
    }
    if (S_ISLNK(st.st_mode)) {
      // C1: "Disallow ... symbolic links".
      result = Fail(Code::corrupt, request,
                    "symbolic link in the archive tree at '" + shown + "' (links are not allowed)",
                    WhereOf(shown));
      break;
    }
    if (S_ISDIR(st.st_mode)) {
      if (expect.directories.count(path) == 0 || depth + 1 >= kMaxPathDepth) {
        result = Fail(Code::corrupt, request,
                      "unindexed directory '" + shown + "' (no inventory record lies below it)",
                      WhereOf(shown));
        break;
      }
      const int sub = ::openat(stream_fd, name.c_str(), O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC);
      if (sub < 0) {
        result = Fail(Code::io_failure, request, "cannot open directory: " + ErrnoText(errno),
                      WhereOf(shown));
        break;
      }
      Fd sub_fd(sub);
      result = WalkTree(sub_fd.get(), path, depth + 1, expect, found, request);
      if (!result.ok()) break;
      continue;
    }
    if (S_ISREG(st.st_mode)) {
      const bool known = expect.files.count(path) != 0 ||
                         (depth == 0 && expect.root_files.count(path) != 0);
      if (!known) {
        // C1: "Disallow ... unindexed payloads".
        result = Fail(Code::corrupt, request,
                      "unindexed file '" + shown + "' (not listed in index.tsv)", WhereOf(shown));
        break;
      }
      (*found)[path] = static_cast<std::uint64_t>(st.st_size);
      continue;
    }
    result = Fail(Code::corrupt, request, "'" + shown + "' is not a regular file or directory",
                  WhereOf(shown));
    break;
  }
  ::closedir(stream);  // also closes stream_fd
  return result;
}

// ---------------------------------------------------------------------------
// Geometry (formulas documented in reader.hpp)
// ---------------------------------------------------------------------------
Geometry ComputeGeometry(const std::vector<double>& r, const std::vector<double>& theta) {
  Geometry g;
  g.nr = r.size() - 1;
  g.ntheta = theta.size() - 1;
  g.r_face_m = r;
  g.theta_face_rad = theta;
  const std::size_t nr = static_cast<std::size_t>(g.nr), nt = static_cast<std::size_t>(g.ntheta);
  // cos(theta_j) - cos(theta_{j+1}) = 2 sin(mean) sin(half width): no
  // cancellation for thin rings or near the axis.
  std::vector<double> dcos(nt);
  for (std::size_t j = 0; j < nt; ++j) {
    dcos[j] = 2.0 * std::sin(0.5 * (theta[j] + theta[j + 1])) * std::sin(0.5 * (theta[j + 1] - theta[j]));
  }
  // sin(theta) on a face; exactly zero on the axis (a collapsed face has no
  // area: §11 "Exact zero at collapsed edges").
  std::vector<double> sin_face(nt + 1);
  for (std::size_t j = 0; j <= nt; ++j) {
    sin_face[j] = (theta[j] == 0.0 || theta[j] == kPi) ? 0.0 : std::sin(theta[j]);
  }
  g.volume_m3.resize(nr * nt);
  g.area_phi_m2.resize(nr * nt);
  g.area_theta_m2.resize(nr * (nt + 1));
  g.area_r_m2.resize((nr + 1) * nt);
  for (std::size_t i = 0; i < nr; ++i) {
    const double dr = r[i + 1] - r[i];
    const double d3 = dr * (r[i + 1] * r[i + 1] + r[i + 1] * r[i] + r[i] * r[i]);  // r+^3 - r-^3
    const double d2 = dr * (r[i + 1] + r[i]);                                      // r+^2 - r-^2
    for (std::size_t j = 0; j < nt; ++j) {
      g.volume_m3[i * nt + j] = (2.0 * kPi / 3.0) * d3 * dcos[j];
      g.area_phi_m2[i * nt + j] = 0.5 * d2 * (theta[j + 1] - theta[j]);
    }
    for (std::size_t j = 0; j <= nt; ++j) g.area_theta_m2[i * (nt + 1) + j] = kPi * d2 * sin_face[j];
  }
  for (std::size_t i = 0; i <= nr; ++i) {
    for (std::size_t j = 0; j < nt; ++j) g.area_r_m2[i * nt + j] = 2.0 * kPi * r[i] * r[i] * dcos[j];
  }
  return g;
}

// Content rules of the series arrays, applied after the hash check.
Status SeriesContentCheck(const IndexRow& row, const void* values, std::uint64_t count) {
  const std::size_t slash = row.path.rfind('/');
  const std::string file_name = slash == std::string::npos ? row.path : row.path.substr(slash + 1);
  return ValidateSeriesArrayContent(file_name, row.dtype, values, count);
}

using ContentCheck = Status (*)(const IndexRow& row, const void* values, std::uint64_t count);

}  // namespace

// ---------------------------------------------------------------------------
// Bundle
// ---------------------------------------------------------------------------
struct Bundle::State {
  std::string directory;
  std::string root_name;
  Fd root_fd;  // the archive directory; pins the opened tree for all reads
  std::string identity;
  std::string schema;
  Metadata root;
  std::vector<IndexRow> index;
  std::map<std::string, std::size_t> row_of;
  ReaderOptions options;

  // Bounded least-recently-used cache of decoded arrays, owned by this
  // reader (C3: "a bounded immutable cache with per-reader ownership").
  struct Entry {
    std::size_t row = 0;
    ArrayPtr array;
    std::uint64_t bytes = 0;
    bool content_checked = false;
  };
  mutable std::mutex mutex;
  mutable std::list<Entry> lru;  // front = most recently used
  mutable std::unordered_map<std::size_t, std::list<Entry>::iterator> cached;
  mutable CacheStats stats;
};

namespace {

// Read, hash-check and decode array record `row_index`.  `check` (may be
// null) is the schema's content rule; it runs before the array is cached or
// returned.
Result<ArrayPtr> ReadArrayRow(const Bundle::State& state, std::size_t row_index, ContentCheck check,
                              const Request& request) {
  const IndexRow& row = state.index[row_index];
  const Where where = WhereOf(row.path);
  if (row.kind != Kind::array) {
    return Fail(Code::invalid_input, request, "record is not an array (kind " +
                                                  std::string(KindName(row.kind)) + ")", where);
  }
  {
    std::lock_guard<std::mutex> lock(state.mutex);
    const auto hit = state.cached.find(row_index);
    if (hit != state.cached.end()) {
      state.lru.splice(state.lru.begin(), state.lru, hit->second);
      ++state.stats.hits;
      Bundle::State::Entry& entry = *hit->second;
      if (check != nullptr && !entry.content_checked) {
        const Status content = check(row, ArrayAccess::Data(*entry.array), entry.array->count());
        if (!content.ok()) return WithContext(content.error(), request.operation, request.requested, where);
        entry.content_checked = true;
      }
      return entry.array;
    }
  }
  if (row.bytes > state.options.max_array_bytes) {
    return Fail(Code::unsupported, request,
                "record has " + FormatU64(row.bytes) + " bytes, more than ReaderOptions::max_array_bytes",
                where);
  }
  if (row.dtype == DType::f64 && !HostBinary64Supported()) {
    return Fail(Code::unsupported, request, "this host does not store IEEE-754 binary64", where);
  }
  // Size first (inside ReadFileBytes), then the hash, then decoding.
  Result<std::string> data = ReadFileBytes(state.root_fd.get(), row.path, row.bytes,
                                           state.options.max_array_bytes, request);
  if (!data.ok()) return data.error();
  const std::string digest = Sha256Hex(data.value());
  if (digest != row.sha256) {
    return Fail(Code::corrupt, request,
                "SHA-256 mismatch: the file hashes to " + digest + " but the inventory says " +
                    row.sha256,
                where);
  }
  const std::uint64_t count = row.bytes / DTypeSize(row.dtype);  // consistent: ValidateIndexRow
  std::shared_ptr<Array> array = ArrayAccess::Decode(row, count, data.value());
  if (check != nullptr) {
    const Status content = check(row, ArrayAccess::Data(*array), count);
    if (!content.ok()) return WithContext(content.error(), request.operation, request.requested, where);
  }
  ArrayPtr result = array;
  std::lock_guard<std::mutex> lock(state.mutex);
  ++state.stats.misses;
  const auto raced = state.cached.find(row_index);
  if (raced != state.cached.end()) return raced->second->array;  // another thread was faster
  if (row.bytes <= state.options.cache_bytes) {
    while (!state.lru.empty() && state.stats.bytes + row.bytes > state.options.cache_bytes) {
      const Bundle::State::Entry& victim = state.lru.back();
      state.stats.bytes -= victim.bytes;
      state.cached.erase(victim.row);
      state.lru.pop_back();
      ++state.stats.evictions;
    }
    Bundle::State::Entry entry;
    entry.row = row_index;
    entry.array = result;
    entry.bytes = row.bytes;
    entry.content_checked = check != nullptr;
    state.lru.push_front(entry);
    state.cached[row_index] = state.lru.begin();
    state.stats.bytes += row.bytes;
    state.stats.entries = state.lru.size();
  }
  state.stats.entries = state.lru.size();
  return result;
}

// Read and hash-check text record `row_index`, then apply the rules of its
// kind (table: rectangular TSV; config: plain text; meta: left to the caller,
// which parses it strictly).
Result<TextPtr> ReadTextRow(const Bundle::State& state, std::size_t row_index,
                            const Request& request) {
  const IndexRow& row = state.index[row_index];
  const Where where = WhereOf(row.path);
  if (row.kind == Kind::array) {
    return Fail(Code::invalid_input, request, "record is an array, not text", where);
  }
  const std::uint64_t limit = row.kind == Kind::meta ? kMaxMetadataBytes : kMaxTextBytes;
  Result<std::string> data = ReadFileBytes(state.root_fd.get(), row.path, row.bytes, limit, request);
  if (!data.ok()) return data.error();
  const std::string digest = Sha256Hex(data.value());
  if (digest != row.sha256) {
    return Fail(Code::corrupt, request,
                "SHA-256 mismatch: the file hashes to " + digest + " but the inventory says " +
                    row.sha256,
                where);
  }
  if (row.kind == Kind::table || row.kind == Kind::config) {
    const Status rules = row.kind == Kind::table ? ValidateTable(data.value())
                                                 : ValidateTextRecord(data.value());
    if (!rules.ok()) return WithContext(rules.error(), request.operation, request.requested, where);
  }
  return std::make_shared<const std::string>(std::move(data.value()));
}

Result<std::size_t> FindRow(const Bundle::State& state, const std::string& path,
                            const Request& request) {
  const auto it = state.row_of.find(path);
  if (it == state.row_of.end()) {
    Where where;
    where.record = path;
    where.cut = CutOfPath(path);
    return Fail(Code::missing_coverage, request, "the inventory has no such record", where);
  }
  return it->second;
}

// Last component of a directory path, ignoring trailing slashes.
std::string LastComponent(const std::string& directory) {
  std::size_t end = directory.size();
  while (end > 1 && directory[end - 1] == '/') --end;
  const std::size_t slash = directory.rfind('/', end - 1);
  return slash == std::string::npos ? directory.substr(0, end)
                                    : directory.substr(slash + 1, end - slash - 1);
}

}  // namespace

Result<Bundle> Bundle::Open(const std::string& directory, const std::string& root_name,
                            const std::string& expected_digest, const std::string& required_schema,
                            const ReaderOptions& options) {
  Request request;
  request.operation = "Archive::Bundle::Open";
  request.requested = "open '" + directory + "' (root " + root_name + ") as schema '" +
                      required_schema + "' with identity " + expected_digest;

  // --- the request itself -------------------------------------------------
  // C1: "Explicitly supply the expected identity out of band".
  if (!IsDigestHex(expected_digest)) {
    return Fail(Code::invalid_input, request,
                "the expected digest is not 64 lowercase hexadecimal characters");
  }
  if (!IsIdentifier(required_schema)) {
    return Fail(Code::invalid_input, request, "the required schema is not an identifier token");
  }
  if (!ValidateRelativePath(root_name).ok() || root_name.find('/') != std::string::npos ||
      root_name.size() < 5 || root_name.compare(root_name.size() - 4, 4, ".txt") != 0 ||
      root_name == kIndexName || root_name == kSealName) {
    return Fail(Code::invalid_input, request, "the root metadata name must be a plain '<name>.txt'");
  }
  if (directory.empty()) return Fail(Code::invalid_input, request, "empty directory name");

  // --- step 1: a real, published directory ---------------------------------
  // C1: "A consumer must not follow a writer's in-progress directory."
  if (LastComponent(directory).find(kInProgressInfix) != std::string::npos) {
    return Fail(Code::invalid_input, request,
                std::string("the directory name contains '") + kInProgressInfix +
                    "': it is a writer's in-progress directory, not a published archive");
  }
  struct stat st;
  if (::lstat(directory.c_str(), &st) != 0) {
    return Fail(Code::io_failure, request, "cannot examine the directory: " + ErrnoText(errno));
  }
  if (S_ISLNK(st.st_mode)) {
    return Fail(Code::corrupt, request,
                "the archive directory is a symbolic link (links are not allowed)");
  }
  if (!S_ISDIR(st.st_mode)) return Fail(Code::invalid_input, request, "not a directory");

  auto state = std::make_shared<State>();
  state->directory = directory;
  state->root_name = root_name;
  state->options = options;
  const int root = ::open(directory.c_str(), O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC);
  if (root < 0) {
    return Fail(Code::io_failure, request, "cannot open the directory: " + ErrnoText(errno));
  }
  state->root_fd = Fd(root);
  const int root_fd = state->root_fd.get();

  // --- step 2: the seal -----------------------------------------------------
  {
    const Probe seal = ProbePath(root_fd, kSealName, nullptr, nullptr);
    if (seal.presence == Presence::missing) {
      // C1: "publish ... only after the seal is complete".  Without a seal
      // the directory is not an archive (an interrupted or unfinished write).
      return Fail(Code::invalid_input, request,
                  "the directory has no SEALED record: it is not a published archive "
                  "(unsealed, in progress or interrupted)",
                  WhereOf(kSealName));
    }
  }
  Result<std::string> seal = ReadFileBytes(root_fd, kSealName, kAnySize, kDigestHexLength + 1, request);
  if (!seal.ok()) return seal.error();
  if (seal.value().size() != kDigestHexLength + 1 || seal.value().back() != '\n' ||
      !IsDigestHex(seal.value().substr(0, kDigestHexLength))) {
    return Fail(Code::corrupt, request,
                "SEALED is not 64 lowercase hexadecimal characters followed by LF", WhereOf(kSealName));
  }
  Result<std::string> root_bytes = ReadFileBytes(root_fd, root_name, kAnySize, kMaxMetadataBytes, request);
  if (!root_bytes.ok()) return root_bytes.error();
  // C1: "The archive identity is the SHA-256 of the exact series.txt bytes."
  state->identity = Sha256Hex(root_bytes.value());
  if (seal.value().substr(0, kDigestHexLength) != state->identity) {
    // Either file may be the altered one; both are named.
    Where where = WhereOf(kSealName);
    where.record = root_name;
    return Fail(Code::corrupt, request,
                std::string("the seal ") + seal.value().substr(0, kDigestHexLength) + " stored in " +
                    kSealName + " is not the SHA-256 " + state->identity + " of " + root_name +
                    " (the seal or the root metadata was altered)",
                where);
  }
  // --- step 3: the out-of-band identity -------------------------------------
  if (state->identity != expected_digest) {
    return Fail(Code::generation_conflict, request,
                "the archive identity is " + state->identity +
                    ", not the expected digest: this is another archive (or another generation)",
                WhereOf(root_name));
  }
  // --- step 4: root metadata --------------------------------------------------
  Result<Metadata> root_meta = ParseMetadata(root_bytes.value());
  if (!root_meta.ok()) {
    return WithContext(root_meta.error(), request.operation, request.requested, WhereOf(root_name));
  }
  state->root = root_meta.value();
  Result<std::string> schema = state->root.GetIdentifier("schema");
  if (!schema.ok()) {
    return WithContext(schema.error(), request.operation, request.requested, WhereOf(root_name));
  }
  state->schema = schema.value();
  if (state->schema != required_schema) {
    // C1: "Reject unknown required versions".
    Where where = WhereOf(root_name);
    where.record = "schema";
    return Fail(Code::unsupported, request,
                "the archive has schema '" + state->schema + "', not the required schema", where);
  }
  Result<std::string> index_digest = state->root.GetDigest("index_digest");
  if (!index_digest.ok()) {
    return WithContext(index_digest.error(), request.operation, request.requested, WhereOf(root_name));
  }
  // --- step 5: the inventory ---------------------------------------------------
  Result<std::string> index_bytes = ReadFileBytes(root_fd, kIndexName, kAnySize, kMaxIndexBytes, request);
  if (!index_bytes.ok()) return index_bytes.error();
  const std::string index_hash = Sha256Hex(index_bytes.value());
  if (index_hash != index_digest.value()) {
    return Fail(Code::corrupt, request,
                "index.tsv hashes to " + index_hash + " but " + root_name + " records index_digest " +
                    index_digest.value(),
                WhereOf(kIndexName));
  }
  Result<std::vector<IndexRow>> rows = ParseIndex(index_bytes.value(), root_name);
  if (!rows.ok()) {
    return WithContext(rows.error(), request.operation, request.requested, WhereOf(kIndexName));
  }
  state->index = std::move(rows.value());
  for (std::size_t i = 0; i < state->index.size(); ++i) state->row_of[state->index[i].path] = i;

  // --- step 6: the tree is exactly the inventory -------------------------------
  TreeExpectation expect;
  expect.root_files = {root_name, kIndexName, kSealName};
  for (const IndexRow& row : state->index) {
    expect.files.insert(row.path);
    for (std::size_t at = row.path.find('/'); at != std::string::npos; at = row.path.find('/', at + 1)) {
      expect.directories.insert(row.path.substr(0, at));
    }
  }
  std::map<std::string, std::uint64_t> found;
  const Status walk = WalkTree(root_fd, "", 0, expect, &found, request);
  if (!walk.ok()) return walk.error();
  for (const IndexRow& row : state->index) {
    const auto it = found.find(row.path);
    if (it == found.end()) {
      // Distinguish a missing file from a directory or link in its place.
      const Probe probe = ProbePath(root_fd, row.path, nullptr, nullptr);
      if (probe.presence != Presence::regular) return ProbeError(probe, request, row.path);
      return Fail(Code::corrupt, request, "file is missing", WhereOf(row.path));
    }
    if (it->second != row.bytes) {
      return Fail(Code::corrupt, request,
                  "file has " + FormatU64(it->second) + " bytes but the inventory says " +
                      FormatU64(row.bytes) + (it->second < row.bytes ? " (truncated)" : " (over-long)"),
                  WhereOf(row.path));
    }
  }
  Bundle bundle;
  bundle.state_ = std::move(state);
  return bundle;
}

const std::string& Bundle::directory() const { return state_->directory; }
const std::string& Bundle::root_name() const { return state_->root_name; }
const std::string& Bundle::identity() const { return state_->identity; }
const std::string& Bundle::schema() const { return state_->schema; }
const Metadata& Bundle::root() const { return state_->root; }
const std::vector<IndexRow>& Bundle::index() const { return state_->index; }

const IndexRow* Bundle::Find(const std::string& path) const {
  const auto it = state_->row_of.find(path);
  return it == state_->row_of.end() ? nullptr : &state_->index[it->second];
}

Result<ArrayPtr> Bundle::ReadArray(const std::string& path) const {
  Request request{"Archive::Bundle::ReadArray", "array record '" + path + "' of '" + state_->directory + "'"};
  Result<std::size_t> row = FindRow(*state_, path, request);
  if (!row.ok()) return row.error();
  return ReadArrayRow(*state_, row.value(), nullptr, request);
}

Result<TextPtr> Bundle::ReadText(const std::string& path) const {
  Request request{"Archive::Bundle::ReadText", "text record '" + path + "' of '" + state_->directory + "'"};
  Result<std::size_t> row = FindRow(*state_, path, request);
  if (!row.ok()) return row.error();
  return ReadTextRow(*state_, row.value(), request);
}

Result<Metadata> Bundle::ReadMetadata(const std::string& path) const {
  Request request{"Archive::Bundle::ReadMetadata",
                  "metadata record '" + path + "' of '" + state_->directory + "'"};
  Result<std::size_t> row = FindRow(*state_, path, request);
  if (!row.ok()) return row.error();
  if (state_->index[row.value()].kind != Kind::meta) {
    return Fail(Code::invalid_input, request, "record is not of kind meta", WhereOf(path));
  }
  Result<TextPtr> text = ReadTextRow(*state_, row.value(), request);
  if (!text.ok()) return text.error();
  Result<Metadata> parsed = ParseMetadata(*text.value());
  if (!parsed.ok()) return WithContext(parsed.error(), request.operation, request.requested, WhereOf(path));
  return parsed;
}

CacheStats Bundle::cache_stats() const {
  std::lock_guard<std::mutex> lock(state_->mutex);
  CacheStats stats = state_->stats;
  stats.entries = state_->lru.size();
  return stats;
}

// ---------------------------------------------------------------------------
// Series
// ---------------------------------------------------------------------------
struct Series::State {
  Bundle bundle;
  std::shared_ptr<const Bundle::State> core;  // the bundle's state (same object)
  SeriesInfo info;
  SeriesLayout layout;
  Geometry geometry;
  std::string grid_digest;
  std::vector<CutInfo> cuts;             // index = ordinal
  std::vector<std::string> cut_digests;  // index = ordinal
  std::vector<std::string> array_names;  // every array name the schema defines for a cut
};

struct Window::State {
  std::shared_ptr<const Series::State> series;  // pins the reader and its cuts
  double begin_s = 0.0;
  double end_s = 0.0;
  std::uint64_t first = 0;
  std::uint64_t last = 0;
  bool final_state = false;  // end_s is the last time of the series
};

namespace {

// Elapsed times of all cuts (strictly increasing: checked by Open).
std::vector<double> Times(const Series::State& series) {
  std::vector<double> times;
  times.reserve(series.cuts.size());
  for (const CutInfo& cut : series.cuts) times.push_back(cut.elapsed_s);
  return times;
}

std::string Interval(double begin_s, double end_s) {
  return "[" + Num(begin_s) + ", " + Num(end_s) + ") s";
}

// Flux imbalance of cut `ordinal` (definition in reader.hpp).
Result<FluxImbalance> MeasureFlux(const Series::State& series, std::uint64_t ordinal,
                                  const Request& request) {
  const Bundle::State& bundle = *series.core;
  ArrayPtr flux[2];
  const char* const names[2] = {"flux_r.bin", "flux_theta.bin"};
  for (int a = 0; a < 2; ++a) {
    Result<std::size_t> row = FindRow(bundle, CutRecordPath(ordinal, names[a]), request);
    if (!row.ok()) return row.error();
    Result<ArrayPtr> array = ReadArrayRow(bundle, row.value(), &SeriesContentCheck, request);
    if (!array.ok()) return array.error();
    flux[a] = array.value();
  }
  const std::vector<double>& fr = *flux[0]->f64();  // (Nr+1) x Ntheta
  const std::vector<double>& ft = *flux[1]->f64();  // Nr x (Ntheta+1)
  const std::size_t nr = static_cast<std::size_t>(series.info.nr);
  const std::size_t nt = static_cast<std::size_t>(series.info.ntheta);
  FluxImbalance out;
  out.ordinal = ordinal;
  for (std::size_t i = 0; i < nr; ++i) {
    for (std::size_t j = 0; j < nt; ++j) {
      const double r_lo = fr[i * nt + j], r_hi = fr[(i + 1) * nt + j];
      const double t_lo = ft[i * (nt + 1) + j], t_hi = ft[i * (nt + 1) + j + 1];
      // §5: "The low-index cell subtracts it and the high-index cell adds it"
      // -- the outward flux of the cell is (high - low) in each direction.
      const double signed_sum = (r_hi - r_lo) + (t_hi - t_lo);
      const double scale = std::fabs(r_hi) + std::fabs(r_lo) + std::fabs(t_hi) + std::fabs(t_lo);
      // §11: "An identically zero scale requires exact zero residual" -- with
      // all four fluxes zero the signed sum is zero, so the ratio is 0.
      // Finite fluxes can still overflow the sums; a ratio of infinities
      // would be NaN and compare false against every limit, so refuse.
      if (!std::isfinite(signed_sum) || !std::isfinite(scale)) {
        Where where = WhereOf(CutRecordPath(ordinal, "flux_r.bin"));
        where.record = "flux_r.bin, flux_theta.bin";
        Error e = Fail(Code::nonphysical, request,
                       "the face fluxes of cell (i=" + FormatU64(i) + ", j=" + FormatU64(j) +
                           ") overflow binary64 when summed; the imbalance cannot be evaluated",
                       where);
        e.index = static_cast<std::int64_t>(i * nt + j);
        return e;
      }
      const double relative = scale > 0.0 ? std::fabs(signed_sum) / scale : 0.0;
      // The first cell initialises the record, so that a cut whose imbalance
      // is zero everywhere still reports a real cell with its real scale.
      if ((i == 0 && j == 0) || relative > out.max_relative) {
        out.max_relative = relative;
        out.i = i;
        out.j = j;
        out.signed_sum_Wb = signed_sum;
        out.scale_Wb = scale;
      }
    }
  }
  return out;
}

Status GateFlux(const Series::State& series, const FluxImbalance& flux, double limit,
                const Request& request) {
  if (flux.max_relative > limit) {
    Where where = WhereOf(CutRecordPath(flux.ordinal, "flux_r.bin"));
    where.record = "flux_r.bin, flux_theta.bin";
    Error e = Fail(Code::nonphysical, request,
                   "magnetic flux imbalance " + Num(flux.max_relative) + " of cell (i=" +
                       FormatU64(flux.i) + ", j=" + FormatU64(flux.j) + ") exceeds the limit " +
                       Num(limit) + " (signed sum " + Num(flux.signed_sum_Wb) + " Wb, scale " +
                       Num(flux.scale_Wb) + " Wb)",
                   where);
    e.index = static_cast<std::int64_t>(flux.i * series.info.ntheta + flux.j);
    return e;
  }
  return Status::Ok();
}

}  // namespace

Result<Series> Series::Open(const std::string& directory, const std::string& expected_digest,
                            const std::string& required_schema, const ReaderOptions& options) {
  Request request;
  request.operation = "Archive::Series::Open";
  request.requested = "open '" + directory + "' as schema '" + required_schema + "' with identity " +
                      expected_digest;
  if (!IsDigestHex(expected_digest)) {
    return Fail(Code::invalid_input, request,
                "the expected digest is not 64 lowercase hexadecimal characters");
  }
  // C1: "Reject unknown required versions": this reader implements version 1.
  if (required_schema != kSeriesSchema) {
    return Fail(Code::unsupported, request,
                std::string("this reader implements only schema '") + kSeriesSchema + "'");
  }
  Result<Bundle> opened = Bundle::Open(directory, kSeriesRootName, expected_digest, required_schema, options);
  if (!opened.ok()) {
    Error e = opened.error();
    e.operation = request.operation;
    return e;
  }
  auto state = std::make_shared<State>();
  state->bundle = opened.value();
  state->core = state->bundle.state_;
  const Bundle::State& bundle = *state->core;

  // --- step 7: series.txt and the normative inventory --------------------------
  Result<SeriesInfo> info = ParseSeriesRoot(bundle.root);
  if (!info.ok()) {
    return WithContext(info.error(), request.operation, request.requested, WhereOf(kSeriesRootName));
  }
  state->info = info.value();
  Result<SeriesLayout> layout = ValidateSeriesInventory(bundle.index, state->info);
  if (!layout.ok()) {
    return WithContext(layout.error(), request.operation, request.requested, WhereOf(kIndexName));
  }
  state->layout = layout.value();
  for (const RecordRule& rule : CutRecordRules(state->info)) {
    if (rule.kind == Kind::array) {
      state->array_names.push_back(rule.file_name.substr(0, rule.file_name.size() - 4));
    }
  }

  // --- step 8: config.txt and the grid -----------------------------------------
  {
    const IndexRow& row = bundle.index[state->layout.config_row];
    // C1: "resolved configuration digest".
    if (row.sha256 != state->info.config_digest) {
      Where where = WhereOf(kSeriesRootName);
      where.record = "config_digest";
      return Fail(Code::corrupt, request,
                  "config_digest " + state->info.config_digest +
                      " is not the inventory hash of config.txt " + row.sha256,
                  where);
    }
    Result<TextPtr> config = ReadTextRow(bundle, state->layout.config_row, request);
    if (!config.ok()) return config.error();
    // C1: "config.txt -- resolved, versioned input".  Strict reading: the
    // resolved configuration is key=value text under the metadata rules and
    // names its own version in a `schema` key.
    Result<Metadata> parsed = ParseMetadata(*config.value());
    if (!parsed.ok()) {
      return WithContext(parsed.error(), request.operation, request.requested, WhereOf("config.txt"));
    }
    Result<std::string> version = parsed.value().GetIdentifier("schema");
    if (!version.ok()) {
      return WithContext(version.error(), request.operation, request.requested, WhereOf("config.txt"));
    }
  }
  std::vector<double> faces[2];
  const std::size_t grid_rows[2] = {state->layout.r_face_row, state->layout.theta_face_row};
  for (int a = 0; a < 2; ++a) {
    Result<ArrayPtr> array = ReadArrayRow(bundle, grid_rows[a], &SeriesContentCheck, request);
    if (!array.ok()) return array.error();
    faces[a] = *array.value()->f64();
  }
  const Status grid = ValidateGridCoordinates(faces[0], faces[1]);
  if (!grid.ok()) {
    return WithContext(grid.error(), request.operation, request.requested, WhereOf("grid"));
  }
  state->geometry = ComputeGeometry(faces[0], faces[1]);
  state->grid_digest = RowsDigest(bundle.index, "grid/");

  // --- step 9: every cut and the lineage ----------------------------------------
  const std::size_t cuts = static_cast<std::size_t>(state->info.cuts);
  state->cuts.reserve(cuts);
  state->cut_digests.reserve(cuts);
  for (std::size_t k = 0; k < cuts; ++k) {
    const std::string path = CutRecordPath(k, "epoch.txt");
    Where where = WhereOf(path);
    Result<TextPtr> text = ReadTextRow(bundle, state->layout.cuts[k].epoch_row, request);
    if (!text.ok()) return text.error();
    Result<Metadata> metadata = ParseMetadata(*text.value());
    if (!metadata.ok()) return WithContext(metadata.error(), request.operation, request.requested, where);
    Result<CutInfo> cut = ParseCutMetadata(metadata.value(), state->info.capabilities.size());
    if (!cut.ok()) return WithContext(cut.error(), request.operation, request.requested, where);
    // The directory name and the record must agree.
    if (cut.value().ordinal != k) {
      where.record = "ordinal";
      return Fail(Code::generation_conflict, request,
                  "epoch.txt has ordinal " + FormatU64(cut.value().ordinal) +
                      " but lies in the directory of cut " + FormatU64(k),
                  where);
    }
    // §14: a "mismatched grid ... cannot enter the next consumer".
    if (cut.value().grid_digest != state->grid_digest) {
      where.record = "grid_digest";
      return Fail(Code::generation_conflict, request,
                  "the cut was written for grid " + cut.value().grid_digest +
                      " but the grid of this archive has digest " + state->grid_digest,
                  where);
    }
    if (cut.value().origin != state->info.origin) {
      where.record = "origin";
      return Fail(Code::generation_conflict, request,
                  "the cut has physical origin '" + cut.value().origin + "' but the series has '" +
                      state->info.origin + "'",
                  where);
    }
    const Status lineage = k == 0 ? ValidateFirstCut(cut.value())
                                  : ValidateCutSuccession(state->cuts[k - 1], state->cut_digests[k - 1],
                                                          cut.value());
    if (!lineage.ok()) return WithContext(lineage.error(), request.operation, request.requested, where);
    state->cuts.push_back(cut.value());
    // C2: "Compute the cut digest over its sorted index rows including
    // terminating LFs."
    state->cut_digests.push_back(RowsDigest(bundle.index, CutDirectory(k) + "/"));
  }
  // C1 "coverage": the declared bounds are the first and last elapsed times.
  if (state->info.coverage_begin_s != state->cuts.front().elapsed_s ||
      state->info.coverage_end_s != state->cuts.back().elapsed_s) {
    Where where = WhereOf(kSeriesRootName);
    where.record = "coverage_begin_s, coverage_end_s";
    return Fail(Code::corrupt, request,
                "the declared coverage " + Interval(state->info.coverage_begin_s, state->info.coverage_end_s) +
                    " is not the span of the cuts " +
                    Interval(state->cuts.front().elapsed_s, state->cuts.back().elapsed_s),
                where);
  }
  Series series;
  series.state_ = std::move(state);
  return series;
}

const Bundle& Series::bundle() const { return state_->bundle; }
const std::string& Series::identity() const { return state_->bundle.identity(); }
const SeriesInfo& Series::info() const { return state_->info; }
const Geometry& Series::geometry() const { return state_->geometry; }
const std::string& Series::grid_digest() const { return state_->grid_digest; }
std::uint64_t Series::cut_count() const { return state_->cuts.size(); }

Result<CutInfo> Series::Cut(std::uint64_t ordinal) const {
  if (ordinal >= state_->cuts.size()) {
    Request request{"Archive::Series::Cut", "cut " + FormatU64(ordinal)};
    return Fail(Code::missing_coverage, request,
                "the series has " + FormatU64(state_->cuts.size()) + " cuts");
  }
  return state_->cuts[static_cast<std::size_t>(ordinal)];
}

Result<std::string> Series::CutDigest(std::uint64_t ordinal) const {
  if (ordinal >= state_->cuts.size()) {
    Request request{"Archive::Series::CutDigest", "cut " + FormatU64(ordinal)};
    return Fail(Code::missing_coverage, request,
                "the series has " + FormatU64(state_->cuts.size()) + " cuts");
  }
  return state_->cut_digests[static_cast<std::size_t>(ordinal)];
}

Result<std::vector<std::string>> Series::CutArrays(std::uint64_t ordinal) const {
  if (ordinal >= state_->cuts.size()) {
    Request request{"Archive::Series::CutArrays", "cut " + FormatU64(ordinal)};
    return Fail(Code::missing_coverage, request,
                "the series has " + FormatU64(state_->cuts.size()) + " cuts");
  }
  const CutRows& rows = state_->layout.cuts[static_cast<std::size_t>(ordinal)];
  const std::vector<IndexRow>& index = state_->bundle.index();
  const std::size_t prefix = CutDirectory(ordinal).size() + 1;
  std::vector<std::string> names;
  for (std::size_t r = rows.first; r < rows.first + rows.count; ++r) {
    if (index[r].kind != Kind::array) continue;
    names.push_back(index[r].path.substr(prefix, index[r].path.size() - prefix - 4));
  }
  return names;
}

Result<TextPtr> Series::Config() const {
  Request request{"Archive::Series::Config", "config.txt of '" + state_->bundle.directory() + "'"};
  return ReadTextRow(*state_->core, state_->layout.config_row, request);
}

Result<Window> Series::Cover(double begin_s, double end_s, const Uses& uses) const {
  const Series::State& series = *state_;
  Request request;
  request.operation = "Archive::Series::Cover";
  request.requested = "cover " + (std::isfinite(begin_s) && std::isfinite(end_s)
                                      ? Interval(begin_s, end_s)
                                      : std::string("a non-finite interval"));
  if (!std::isfinite(begin_s) || !std::isfinite(end_s)) {
    return Fail(Code::invalid_input, request, "the interval bounds must be finite");
  }
  if (end_s < begin_s) return Fail(Code::invalid_input, request, "the interval ends before it begins");
  const std::vector<double> times = Times(series);
  const double t_first = times.front(), t_last = times.back();
  const std::string available =
      "the series covers [" + Num(t_first) + ", " + Num(t_last) + "] s (the last time only as the final state)";
  if (begin_s < t_first || end_s > t_last) {
    return Fail(Code::missing_coverage, request, "the interval is not covered: " + available);
  }
  // C3: "equality to the last time supported only as the final state".  The
  // half-open interval [t, t) is empty, so a single instant can only be the
  // final state.
  if (begin_s == end_s && begin_s != t_last) {
    return Fail(Code::invalid_input, request,
                "the half-open interval is empty; a single instant is supported only at the last "
                "time of the series (the final state)");
  }

  auto window = std::make_shared<Window::State>();
  window->series = state_;
  window->begin_s = begin_s;
  window->end_s = end_s;
  window->final_state = end_s == t_last;
  if (begin_s == t_last) {
    window->first = window->last = times.size() - 1;
  } else {
    // Last cut at or before begin_s (left-closed) ...
    window->first = static_cast<std::uint64_t>(std::upper_bound(times.begin(), times.end(), begin_s) -
                                               times.begin()) - 1;
    // ... and first cut at or after end_s: [begin_s, end_s) lies inside
    // [t_first_cut, t_last_cut) and every instant of it has both neighbours.
    window->last = static_cast<std::uint64_t>(std::lower_bound(times.begin(), times.end(), end_s) -
                                              times.begin());
  }

  // --- what the consumer uses ---------------------------------------------------
  std::uint64_t needed_mask = 0;
  for (const std::string& capability : uses.capabilities) {
    const auto it = std::find(series.info.capabilities.begin(), series.info.capabilities.end(), capability);
    if (it == series.info.capabilities.end()) {
      Where where;
      where.record = "capabilities";
      where.file = kSeriesRootName;
      return Fail(Code::missing_coverage, request,
                  "capability '" + capability + "' is not provided by this series", where);
    }
    needed_mask |= std::uint64_t{1} << static_cast<unsigned>(it - series.info.capabilities.begin());
  }
  for (const std::string& name : uses.arrays) {
    if (std::find(series.array_names.begin(), series.array_names.end(), name) == series.array_names.end()) {
      return Fail(Code::invalid_input, request,
                  "'" + name + "' is not an array name of amhd-series-1 for this series");
    }
  }
  const Bundle::State& bundle = *series.core;
  for (std::uint64_t k = window->first; k <= window->last; ++k) {
    const CutInfo& cut = series.cuts[static_cast<std::size_t>(k)];
    Where where;
    where.cut = static_cast<std::int64_t>(k);
    where.file = CutRecordPath(k, "epoch.txt");
    if ((cut.capability_mask & needed_mask) != needed_mask) {
      std::string missing;
      for (std::size_t bit = 0; bit < series.info.capabilities.size(); ++bit) {
        const std::uint64_t flag = std::uint64_t{1} << bit;
        if ((needed_mask & flag) != 0 && (cut.capability_mask & flag) == 0) {
          missing += (missing.empty() ? "'" : ", '") + series.info.capabilities[bit] + "'";
        }
      }
      where.record = "capability_mask";
      return Fail(Code::missing_coverage, request,
                  "cut " + FormatU64(k) + " at " + Num(cut.elapsed_s) + " s lacks capability " + missing +
                      "; the interval is not contiguously covered for this use",
                  where);
    }
    if (!uses.scope.empty() && cut.scope != uses.scope) {
      where.record = "scope";
      return Fail(Code::missing_coverage, request,
                  "cut " + FormatU64(k) + " has scope '" + cut.scope + "', not the required '" +
                      uses.scope + "'",
                  where);
    }
    for (const std::string& name : uses.arrays) {
      const std::string path = CutRecordPath(k, name + ".bin");
      if (bundle.row_of.count(path) == 0) {
        where.file.clear();
        where.record = path;
        return Fail(Code::missing_coverage, request,
                    "cut " + FormatU64(k) + " at " + Num(cut.elapsed_s) + " s does not hold array '" +
                        name + "'",
                    where);
      }
    }
    // C3: "A missing interior cut invalidates the interval."  Open verified
    // the tree, but the files may have been removed since; a window is only
    // granted over cuts that are present now with their inventoried sizes.
    const CutRows& rows = series.layout.cuts[static_cast<std::size_t>(k)];
    for (std::size_t r = rows.first; r < rows.first + rows.count; ++r) {
      const IndexRow& row = bundle.index[r];
      const Probe probe = ProbePath(bundle.root_fd.get(), row.path, nullptr, nullptr);
      if (probe.presence != Presence::regular || probe.size != row.bytes) {
        where.file = row.path;
        where.record.clear();
        return Fail(Code::missing_coverage, request,
                    "cut " + FormatU64(k) + " at " + Num(cut.elapsed_s) +
                        " s is missing or altered on disk; a missing cut invalidates the interval",
                    where);
      }
    }
  }
  Window out;
  out.state_ = std::move(window);
  return out;
}

Result<VerifyReport> Series::VerifyAll(const VerifyOptions& options) const {
  const Series::State& series = *state_;
  const Bundle::State& bundle = *series.core;
  Request request;
  request.operation = "Archive::Series::VerifyAll";
  request.requested = "verify every record of '" + bundle.directory + "'";
  if (options.gate_flux_imbalance &&
      (!std::isfinite(options.max_flux_imbalance) || options.max_flux_imbalance < 0.0)) {
    return Fail(Code::invalid_input, request, "the flux imbalance limit must be finite and >= 0");
  }
  VerifyReport report;
  report.flux_gated = options.gate_flux_imbalance;
  report.flux_limit = options.max_flux_imbalance;
  report.cuts.resize(series.cuts.size());
  for (std::size_t k = 0; k < series.cuts.size(); ++k) {
    report.cuts[k].info = series.cuts[k];
    report.cuts[k].digest = series.cut_digests[k];
  }
  for (std::size_t r = 0; r < bundle.index.size(); ++r) {
    const IndexRow& row = bundle.index[r];
    if (row.kind == Kind::array) {
      Result<ArrayPtr> array = ReadArrayRow(bundle, r, &SeriesContentCheck, request);
      if (!array.ok()) return array.error();
    } else {
      Result<TextPtr> text = ReadTextRow(bundle, r, request);
      if (!text.ok()) return text.error();
      if (row.kind == Kind::meta) {
        // The epoch records were parsed by Open; make sure the bytes on disk
        // still parse to the pinned values.
        const std::int64_t cut = CutOfPath(row.path);
        Result<Metadata> metadata = ParseMetadata(*text.value());
        if (!metadata.ok()) {
          return WithContext(metadata.error(), request.operation, request.requested, WhereOf(row.path));
        }
        Result<CutInfo> parsed = ParseCutMetadata(metadata.value(), series.info.capabilities.size());
        if (!parsed.ok()) {
          return WithContext(parsed.error(), request.operation, request.requested, WhereOf(row.path));
        }
        if (cut < 0 || parsed.value().ordinal != static_cast<std::uint64_t>(cut)) {
          return Fail(Code::generation_conflict, request, "epoch.txt does not belong to its directory",
                      WhereOf(row.path));
        }
      }
    }
    ++report.records;
    report.bytes += row.bytes;
    const std::int64_t cut = CutOfPath(row.path);
    if (cut >= 0) {
      ++report.cuts[static_cast<std::size_t>(cut)].records;
      report.cuts[static_cast<std::size_t>(cut)].bytes += row.bytes;
    }
  }
  for (std::size_t k = 0; k < series.cuts.size(); ++k) {
    Result<FluxImbalance> flux = MeasureFlux(series, k, request);
    if (!flux.ok()) return flux.error();
    report.cuts[k].flux = flux.value();
    if (k == 0 || flux.value().max_relative > report.worst_flux.max_relative) {
      report.worst_flux = flux.value();
    }
    if (options.gate_flux_imbalance) {
      const Status gate = GateFlux(series, flux.value(), options.max_flux_imbalance, request);
      if (!gate.ok()) return gate.error();
    }
  }
  return report;
}

// ---------------------------------------------------------------------------
// Window
// ---------------------------------------------------------------------------
double Window::begin_s() const { return state_->begin_s; }
double Window::end_s() const { return state_->end_s; }
std::uint64_t Window::first_ordinal() const { return state_->first; }
std::uint64_t Window::last_ordinal() const { return state_->last; }
bool Window::reaches_final_state() const { return state_->final_state; }

namespace {

// A cut ordinal must belong to the window: only its cuts were validated.
Status RequireInWindow(const Window::State& window, std::uint64_t ordinal, const Request& request) {
  if (ordinal < window.first || ordinal > window.last) {
    Where where;
    where.cut = static_cast<std::int64_t>(ordinal);
    return Fail(Code::missing_coverage, request,
                "cut " + FormatU64(ordinal) + " is outside the window (cuts " + FormatU64(window.first) +
                    ".." + FormatU64(window.last) + ")",
                where);
  }
  return Status::Ok();
}

}  // namespace

Result<CutInfo> Window::Cut(std::uint64_t ordinal) const {
  Request request{"Archive::Window::Cut", "cut " + FormatU64(ordinal) + " of window " +
                                              Interval(state_->begin_s, state_->end_s)};
  const Status inside = RequireInWindow(*state_, ordinal, request);
  if (!inside.ok()) return inside.error();
  return state_->series->cuts[static_cast<std::size_t>(ordinal)];
}

Result<Bracket> Window::Locate(double epoch_s) const {
  const Window::State& window = *state_;
  Request request{"Archive::Window::Locate",
                  "bracketing cuts of " + (std::isfinite(epoch_s) ? Num(epoch_s) + " s" : std::string("a non-finite time")) +
                      " in window " + Interval(window.begin_s, window.end_s)};
  if (!std::isfinite(epoch_s)) return Fail(Code::invalid_input, request, "the time must be finite");
  if (epoch_s < window.begin_s || epoch_s > window.end_s) {
    return Fail(Code::missing_coverage, request, "the time is outside the window");
  }
  const std::vector<CutInfo>& cuts = window.series->cuts;
  Bracket bracket;
  if (epoch_s == window.end_s) {
    // Right-open interval: the end is not part of the window, except that the
    // last time of the series is supported as the final state (C3).
    if (!window.final_state) {
      return Fail(Code::missing_coverage, request,
                  "the window is right-open: its end is not covered; equality is supported only at "
                  "the last time of the series");
    }
    bracket.lower = bracket.upper = cuts.size() - 1;
    bracket.lower_s = bracket.upper_s = cuts.back().elapsed_s;
    bracket.final_state = true;
    return bracket;
  }
  // begin_s <= epoch_s < end_s: the last cut of the window at or before it.
  std::uint64_t k = window.first;
  while (k + 1 <= window.last && cuts[static_cast<std::size_t>(k + 1)].elapsed_s <= epoch_s) ++k;
  bracket.lower = k;
  bracket.upper = k + 1;
  bracket.lower_s = cuts[static_cast<std::size_t>(k)].elapsed_s;
  bracket.upper_s = cuts[static_cast<std::size_t>(k + 1)].elapsed_s;
  return bracket;
}

bool Window::Has(std::uint64_t ordinal, const std::string& name) const {
  if (ordinal < state_->first || ordinal > state_->last) return false;
  const IndexRow* row = state_->series->bundle.Find(CutRecordPath(ordinal, name + ".bin"));
  return row != nullptr && row->kind == Kind::array;
}

Result<ArrayPtr> Window::Read(std::uint64_t ordinal, const std::string& name) const {
  Request request{"Archive::Window::Read", "array '" + name + "' of cut " + FormatU64(ordinal) +
                                               " in window " + Interval(state_->begin_s, state_->end_s)};
  // A name the schema does not define is a wrong request (invalid_input); a
  // defined array that this cut does not hold is missing coverage.  The
  // check also keeps arbitrary caller text out of the path that is built.
  const std::vector<std::string>& known = state_->series->array_names;
  if (std::find(known.begin(), known.end(), name) == known.end()) {
    return Fail(Code::invalid_input, request,
                "'" + name + "' is not an array name of amhd-series-1 for this series");
  }
  const Status inside = RequireInWindow(*state_, ordinal, request);
  if (!inside.ok()) return inside.error();
  const Bundle::State& bundle = *state_->series->core;
  Result<std::size_t> row = FindRow(bundle, CutRecordPath(ordinal, name + ".bin"), request);
  if (!row.ok()) return row.error();
  return ReadArrayRow(bundle, row.value(), &SeriesContentCheck, request);
}

Result<TextPtr> Window::Ledger(std::uint64_t ordinal) const {
  Request request{"Archive::Window::Ledger", "ledger.tsv of cut " + FormatU64(ordinal) + " in window " +
                                                 Interval(state_->begin_s, state_->end_s)};
  const Status inside = RequireInWindow(*state_, ordinal, request);
  if (!inside.ok()) return inside.error();
  const Bundle::State& bundle = *state_->series->core;
  Result<std::size_t> row = FindRow(bundle, CutRecordPath(ordinal, "ledger.tsv"), request);
  if (!row.ok()) return row.error();
  return ReadTextRow(bundle, row.value(), request);
}

Result<FluxImbalance> Window::MeasureFluxImbalance(std::uint64_t ordinal) const {
  Request request{"Archive::Window::MeasureFluxImbalance",
                  "magnetic flux imbalance of cut " + FormatU64(ordinal)};
  const Status inside = RequireInWindow(*state_, ordinal, request);
  if (!inside.ok()) return inside.error();
  return MeasureFlux(*state_->series, ordinal, request);
}

Status Window::CheckFluxImbalance(std::uint64_t ordinal, double limit) const {
  Request request{"Archive::Window::CheckFluxImbalance",
                  "magnetic flux imbalance of cut " + FormatU64(ordinal) + " within the caller's limit"};
  if (!std::isfinite(limit) || limit < 0.0) {
    return Fail(Code::invalid_input, request, "the limit must be finite and >= 0");
  }
  const Status inside = RequireInWindow(*state_, ordinal, request);
  if (!inside.ok()) return inside;
  Result<FluxImbalance> flux = MeasureFlux(*state_->series, ordinal, request);
  if (!flux.ok()) return flux.error();
  return GateFlux(*state_->series, flux.value(), limit, request);
}

}  // namespace AMPS::MHD::Archive
