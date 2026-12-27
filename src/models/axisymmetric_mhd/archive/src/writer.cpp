// writer.cpp -- implementation of amps_mhd/writer.hpp.
//
// The transaction is described in writer.hpp.  This file contains every
// file-modifying call of the archive layer (mkdirat, openat with O_CREAT |
// O_EXCL, write, fsync, renameat2/renameat, unlinkat).  It does not use the
// reader: the read-back check before sealing has its own small read path, so
// that reader and writer share nothing but the codec (proposal §3.1).
#include "amps_mhd/writer.hpp"

#include <dirent.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/syscall.h>
#include <sys/types.h>
#include <unistd.h>

#include <cerrno>
#include <chrono>
#include <cstdio>
#include <limits>
#include <map>
#include <set>
#include <system_error>
#include <utility>

#include "amps_mhd/sha256.hpp"

namespace AMPS::MHD::Archive {

// ---------------------------------------------------------------------------
// ArrayRef factories
// ---------------------------------------------------------------------------
namespace {

ArrayRef MakeRef(std::string name, DType dtype, std::vector<std::uint64_t> shape, std::string unit,
                 const void* data, std::uint64_t count) {
  ArrayRef ref;
  ref.name = std::move(name);
  ref.dtype = dtype;
  ref.shape = std::move(shape);
  ref.unit = std::move(unit);
  ref.data = data;
  ref.count = count;
  return ref;
}

}  // namespace

ArrayRef ArrayRef::F64(std::string name, std::vector<std::uint64_t> shape, std::string unit,
                       const double* values, std::uint64_t count) {
  return MakeRef(std::move(name), DType::f64, std::move(shape), std::move(unit), values, count);
}
ArrayRef ArrayRef::F64(std::string name, std::vector<std::uint64_t> shape, std::string unit,
                       const std::vector<double>& values) {
  return MakeRef(std::move(name), DType::f64, std::move(shape), std::move(unit), values.data(),
                 values.size());
}
ArrayRef ArrayRef::U64(std::string name, std::vector<std::uint64_t> shape, std::string unit,
                       const std::vector<std::uint64_t>& values) {
  return MakeRef(std::move(name), DType::u64, std::move(shape), std::move(unit), values.data(),
                 values.size());
}
ArrayRef ArrayRef::U32(std::string name, std::vector<std::uint64_t> shape, std::string unit,
                       const std::vector<std::uint32_t>& values) {
  return MakeRef(std::move(name), DType::u32, std::move(shape), std::move(unit), values.data(),
                 values.size());
}
ArrayRef ArrayRef::U8(std::string name, std::vector<std::uint64_t> shape, std::string unit,
                      const std::vector<std::uint8_t>& values) {
  return MakeRef(std::move(name), DType::u8, std::move(shape), std::move(unit), values.data(),
                 values.size());
}

namespace {

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------
std::string ErrnoText(int err) { return std::error_code(err, std::generic_category()).message(); }

// The codec reports malformed STORED data as Code::corrupt.  When the same
// rule rejects a value the caller is about to store, nothing is corrupt yet:
// the caller's input is invalid.
Error AsInput(Error e) {
  if (e.code == Code::corrupt) e.code = Code::invalid_input;
  return e;
}

struct Request {
  std::string operation;
  std::string requested;
};

Error Fail(Code code, const Request& request, const std::string& problem,
           const Where& where = Where()) {
  return MakeArchiveError(code, request.operation, request.requested, problem, where);
}

Where FileWhere(const std::string& path) {
  Where where;
  where.file = path;
  return where;
}

// RENAME_NOREPLACE of <linux/fs.h>; defined here so that the build does not
// depend on the C library exposing renameat2 (glibc >= 2.28 does).
constexpr unsigned kRenameNoReplace = 1u;

// 16 hexadecimal characters that make the temporary name unpredictable and
// unique.  Uniqueness is NOT assumed: mkdir must create the directory.
std::string RandomSuffix(unsigned attempt) {
  std::uint64_t value = 0;
  bool have = false;
  const int fd = ::open("/dev/urandom", O_RDONLY | O_CLOEXEC);
  if (fd >= 0) {
    unsigned char bytes[8];
    const ssize_t got = ::read(fd, bytes, sizeof bytes);
    ::close(fd);
    if (got == static_cast<ssize_t>(sizeof bytes)) {
      for (unsigned char b : bytes) value = (value << 8) | b;
      have = true;
    }
  }
  if (!have) {
    // No entropy device: clock, process id and attempt number.  The name only
    // has to differ from existing entries; mkdir enforces freshness.
    const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
    value = static_cast<std::uint64_t>(now) * 0x9e3779b97f4a7c15ull;
    value ^= static_cast<std::uint64_t>(::getpid()) << 32;
    value += attempt;
  }
  static const char* const hex = "0123456789abcdef";
  std::string out(16, '0');
  for (int i = 15; i >= 0; --i) {
    out[static_cast<std::size_t>(i)] = hex[value & 0x0fu];
    value >>= 4;
  }
  return out;
}

Status WriteAll(int fd, const void* data, std::size_t size, const Request& request,
                const std::string& path) {
  const char* at = static_cast<const char*>(data);
  std::size_t left = size;
  while (left > 0) {
    const ssize_t put = ::write(fd, at, left);
    if (put < 0) {
      if (errno == EINTR) continue;
      return Fail(Code::io_failure, request, "write failed: " + ErrnoText(errno), FileWhere(path));
    }
    at += put;
    left -= static_cast<std::size_t>(put);
  }
  return Status::Ok();
}

// fsync a directory given relative to `base_fd` ("." for base_fd itself).
Status SyncDirectoryAt(int base_fd, const std::string& relpath, const Request& request) {
  const int fd = ::openat(base_fd, relpath.c_str(), O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC);
  if (fd < 0) {
    return Fail(Code::io_failure, request, "cannot open directory for sync: " + ErrnoText(errno),
                FileWhere(relpath));
  }
  const int rc = ::fsync(fd);
  const int err = errno;
  ::close(fd);
  if (rc != 0) {
    return Fail(Code::io_failure, request, "directory sync failed: " + ErrnoText(err), FileWhere(relpath));
  }
  return Status::Ok();
}

// Names of the entries of a directory (without "." and "..").
bool ListDirectory(int dir_fd, std::vector<std::string>* names, int* err) {
  const int stream_fd = ::openat(dir_fd, ".", O_RDONLY | O_DIRECTORY | O_CLOEXEC);
  if (stream_fd < 0) {
    *err = errno;
    return false;
  }
  DIR* stream = ::fdopendir(stream_fd);
  if (stream == nullptr) {
    *err = errno;
    ::close(stream_fd);
    return false;
  }
  bool ok = true;
  for (;;) {
    errno = 0;
    const struct dirent* entry = ::readdir(stream);
    if (entry == nullptr) {
      if (errno != 0) {
        *err = errno;
        ok = false;
      }
      break;
    }
    const std::string name = entry->d_name;
    if (name != "." && name != "..") names->push_back(name);
  }
  ::closedir(stream);
  return ok;
}

// Best-effort removal of everything below a directory this writer created.
// Never follows a symbolic link (unlinkat removes the link itself).
void RemoveTreeAt(int dir_fd, unsigned depth) {
  if (depth > 64) return;
  ::fchmod(dir_fd, 0700);  // our own directory: make sure entries can be removed
  std::vector<std::string> names;
  int err = 0;
  if (!ListDirectory(dir_fd, &names, &err)) return;
  for (const std::string& name : names) {
    struct stat st;
    if (::fstatat(dir_fd, name.c_str(), &st, AT_SYMLINK_NOFOLLOW) != 0) continue;
    if (S_ISDIR(st.st_mode)) {
      const int sub = ::openat(dir_fd, name.c_str(), O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC);
      if (sub >= 0) {
        RemoveTreeAt(sub, depth + 1);
        ::close(sub);
      }
      ::unlinkat(dir_fd, name.c_str(), AT_REMOVEDIR);
    } else {
      ::unlinkat(dir_fd, name.c_str(), 0);
    }
  }
}

// SHA-256 and size of a regular file below `base_fd`, read back from the
// file system (C1: "Close, sync and check files").
Status HashFileAt(int base_fd, const std::string& relpath, std::uint64_t expected_bytes,
                  std::string* digest, const Request& request) {
  const int fd = ::openat(base_fd, relpath.c_str(), O_RDONLY | O_NOFOLLOW | O_CLOEXEC);
  if (fd < 0) {
    return Fail(Code::io_failure, request, "cannot reopen written file: " + ErrnoText(errno),
                FileWhere(relpath));
  }
  struct stat st;
  if (::fstat(fd, &st) != 0 || !S_ISREG(st.st_mode)) {
    ::close(fd);
    return Fail(Code::io_failure, request, "written file is not a regular file", FileWhere(relpath));
  }
  if (static_cast<std::uint64_t>(st.st_size) != expected_bytes) {
    ::close(fd);
    return Fail(Code::io_failure, request,
                "written file has " + FormatU64(static_cast<std::uint64_t>(st.st_size)) +
                    " bytes on disk, expected " + FormatU64(expected_bytes),
                FileWhere(relpath));
  }
  Sha256 hash;
  std::vector<char> buffer(1u << 16);
  std::uint64_t total = 0;
  for (;;) {
    const ssize_t got = ::read(fd, buffer.data(), buffer.size());
    if (got < 0) {
      if (errno == EINTR) continue;
      const int err = errno;
      ::close(fd);
      return Fail(Code::io_failure, request, "read-back failed: " + ErrnoText(err), FileWhere(relpath));
    }
    if (got == 0) break;
    hash.Update(buffer.data(), static_cast<std::size_t>(got));
    total += static_cast<std::uint64_t>(got);
  }
  ::close(fd);
  if (total != expected_bytes) {
    return Fail(Code::io_failure, request, "read-back returned a different number of bytes",
                FileWhere(relpath));
  }
  *digest = DigestHex(hash.Finish());
  return Status::Ok();
}

}  // namespace

// ---------------------------------------------------------------------------
// BundleWriter
// ---------------------------------------------------------------------------
struct BundleWriter::Impl {
  std::string target;       // as given (trailing slashes removed)
  std::string target_name;  // last component
  std::string temp_name;    // <target_name>.amhd-partial.<16 hex>
  std::string temp_path;    // <parent>/<temp_name>; empty once published or removed
  std::string schema;
  std::string root_name;
  WriterOptions options;
  int parent_fd = -1;  // the common parent of target and temporary directory
  int temp_fd = -1;    // the temporary directory
  std::map<std::string, IndexRow> rows;  // sorted by path (bytewise)
  std::set<std::string> directories;     // created below the temporary directory
  bool published = false;
  bool failed = false;
  Error first_error;

  // Remove the temporary directory and everything in it.
  void RemoveTemporary() {
    if (temp_fd >= 0) {
      RemoveTreeAt(temp_fd, 0);
      ::close(temp_fd);
      temp_fd = -1;
      if (parent_fd >= 0) ::unlinkat(parent_fd, temp_name.c_str(), AT_REMOVEDIR);
    }
    temp_path.clear();
  }

  // Record the first failure and leave nothing behind (writer.hpp, step 5).
  Error Poison(const Error& error) {
    if (!failed) {
      failed = true;
      first_error = error;
    }
    if (!published) RemoveTemporary();
    return error;
  }

  ~Impl() {
    if (!published) RemoveTemporary();
    if (temp_fd >= 0) ::close(temp_fd);
    if (parent_fd >= 0) ::close(parent_fd);
  }
};

namespace {

// Common entry check of every mutating call.
Status Usable(const BundleWriter::Impl* w, const Request& request) {
  if (w == nullptr) return Fail(Code::invalid_input, request, "the writer was moved from");
  if (w->failed) return w->first_error;  // step 5: every later call returns the first error
  if (w->published) return Fail(Code::invalid_input, request, "the archive is already published");
  return Status::Ok();
}

// Create the directories of `relpath` below the temporary directory.
Status EnsureDirectories(BundleWriter::Impl& w, const std::string& relpath, const Request& request) {
  for (std::size_t at = relpath.find('/'); at != std::string::npos; at = relpath.find('/', at + 1)) {
    const std::string dir = relpath.substr(0, at);
    if (w.directories.count(dir) != 0) continue;
    if (::mkdirat(w.temp_fd, dir.c_str(), 0777) != 0) {
      return Fail(Code::io_failure, request, "cannot create directory: " + ErrnoText(errno), FileWhere(dir));
    }
    w.directories.insert(dir);
  }
  return Status::Ok();
}

// Create a NEW file (O_EXCL: never overwrite), returning its descriptor.
Result<int> CreateFile(BundleWriter::Impl& w, const std::string& relpath, const Request& request) {
  const Status dirs = EnsureDirectories(w, relpath, request);
  if (!dirs.ok()) return dirs.error();
  const int fd = ::openat(w.temp_fd, relpath.c_str(),
                          O_WRONLY | O_CREAT | O_EXCL | O_NOFOLLOW | O_CLOEXEC, 0666);
  if (fd < 0) {
    return Fail(Code::io_failure, request, "cannot create file: " + ErrnoText(errno), FileWhere(relpath));
  }
  return fd;
}

// fsync and close a file that was just written (C1: "Close, sync").
Status FinishFile(int fd, const std::string& relpath, const Request& request) {
  if (::fsync(fd) != 0) {
    const int err = errno;
    ::close(fd);
    return Fail(Code::io_failure, request, "fsync failed: " + ErrnoText(err), FileWhere(relpath));
  }
  if (::close(fd) != 0) {
    return Fail(Code::io_failure, request, "close failed: " + ErrnoText(errno), FileWhere(relpath));
  }
  return Status::Ok();
}

// Write a whole small file, sync it and read it back.
Status WriteWholeFile(BundleWriter::Impl& w, const std::string& relpath, const std::string& bytes,
                      const Request& request) {
  Result<int> fd = CreateFile(w, relpath, request);
  if (!fd.ok()) return fd.error();
  const Status put = WriteAll(fd.value(), bytes.data(), bytes.size(), request, relpath);
  if (!put.ok()) {
    ::close(fd.value());
    return put;
  }
  const Status done = FinishFile(fd.value(), relpath, request);
  if (!done.ok()) return done;
  std::string digest;
  const Status check = HashFileAt(w.temp_fd, relpath, bytes.size(), &digest, request);
  if (!check.ok()) return check;
  if (digest != Sha256Hex(bytes)) {
    return Fail(Code::io_failure, request, "the file read back differs from what was written",
                FileWhere(relpath));
  }
  return Status::Ok();
}

// Rules on a new record's path relative to the records already added.
Status CheckNewPath(const BundleWriter::Impl& w, const std::string& path, const Request& request) {
  if (path == kIndexName || path == kSealName || path == w.root_name) {
    return Fail(Code::invalid_input, request, "the name is reserved for the archive itself", FileWhere(path));
  }
  if (w.rows.count(path) != 0) {
    // C1: "Disallow ... duplicate records".
    return Fail(Code::invalid_input, request, "the record already exists", FileWhere(path));
  }
  if (w.directories.count(path) != 0) {
    return Fail(Code::invalid_input, request, "the name is already a directory of another record",
                FileWhere(path));
  }
  for (std::size_t at = path.find('/'); at != std::string::npos; at = path.find('/', at + 1)) {
    if (w.rows.count(path.substr(0, at)) != 0) {
      return Fail(Code::invalid_input, request, "a directory of the path is already a record",
                  FileWhere(path));
    }
  }
  return Status::Ok();
}

// The temporary tree must hold exactly the inventory (no stray file, no
// link, nothing missing) before it is sealed.
Status CheckTree(const BundleWriter::Impl& w, int dir_fd, const std::string& prefix,
                 std::set<std::string>* files, const Request& request) {
  std::vector<std::string> names;
  int err = 0;
  if (!ListDirectory(dir_fd, &names, &err)) {
    return Fail(Code::io_failure, request, "cannot list the temporary directory: " + ErrnoText(err),
                FileWhere(prefix));
  }
  for (const std::string& name : names) {
    const std::string path = prefix.empty() ? name : prefix + "/" + name;
    struct stat st;
    if (::fstatat(dir_fd, name.c_str(), &st, AT_SYMLINK_NOFOLLOW) != 0) {
      return Fail(Code::io_failure, request, "cannot examine entry: " + ErrnoText(errno), FileWhere(path));
    }
    if (S_ISDIR(st.st_mode)) {
      if (w.directories.count(path) == 0) {
        return Fail(Code::io_failure, request, "a directory this writer did not create appeared",
                    FileWhere(path));
      }
      const int sub = ::openat(dir_fd, name.c_str(), O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC);
      if (sub < 0) {
        return Fail(Code::io_failure, request, "cannot open directory: " + ErrnoText(errno), FileWhere(path));
      }
      const Status below = CheckTree(w, sub, path, files, request);
      ::close(sub);
      if (!below.ok()) return below;
    } else if (S_ISREG(st.st_mode)) {
      if (w.rows.count(path) == 0) {
        return Fail(Code::io_failure, request, "a file this writer did not record appeared", FileWhere(path));
      }
      files->insert(path);
    } else {
      return Fail(Code::io_failure, request, "a link or special file appeared", FileWhere(path));
    }
  }
  return Status::Ok();
}

// Atomic same-directory rename without replacement (writer.hpp, step 4).
Status PublishRename(BundleWriter::Impl& w, const Request& request) {
  const Where where = FileWhere(w.target);
  const std::string exists =
      "the target already exists; nothing was replaced and nothing was published";
  if (w.options.publish == PublishMethod::automatic) {
#if defined(SYS_renameat2)
    const long rc = ::syscall(SYS_renameat2, w.parent_fd, w.temp_name.c_str(), w.parent_fd,
                              w.target_name.c_str(), kRenameNoReplace);
    if (rc == 0) return Status::Ok();
    const int err = errno;
    if (err == EEXIST) return Fail(Code::invalid_input, request, exists, where);
    if (err != ENOSYS && err != EINVAL && err != EOPNOTSUPP) {
      return Fail(Code::io_failure, request, "rename without replacement failed: " + ErrnoText(err), where);
    }
    // The kernel or the filesystem does not know RENAME_NOREPLACE: fall
    // through to the exclusive-claim method.
#endif
  }
  // Exclusive claim: mkdir fails if ANYTHING exists at the target, so this
  // writer never replaces someone else's entry.
  if (::mkdirat(w.parent_fd, w.target_name.c_str(), 0777) != 0) {
    const int err = errno;
    if (err == EEXIST) return Fail(Code::invalid_input, request, exists, where);
    return Fail(Code::io_failure, request, "cannot claim the target name: " + ErrnoText(err), where);
  }
  // rename(2) atomically replaces an EMPTY directory: the claim made above.
  if (::renameat(w.parent_fd, w.temp_name.c_str(), w.parent_fd, w.target_name.c_str()) != 0) {
    const int err = errno;
    ::unlinkat(w.parent_fd, w.target_name.c_str(), AT_REMOVEDIR);  // drop the (still empty) claim
    return Fail(Code::io_failure, request, "rename onto the claimed target failed: " + ErrnoText(err),
                where);
  }
  return Status::Ok();
}

}  // namespace

BundleWriter::BundleWriter(std::unique_ptr<Impl> impl) : impl_(std::move(impl)) {}
BundleWriter::BundleWriter(BundleWriter&& other) noexcept = default;
BundleWriter& BundleWriter::operator=(BundleWriter&& other) noexcept = default;
BundleWriter::~BundleWriter() = default;  // Impl's destructor abandons

Result<BundleWriter> BundleWriter::Create(const std::string& target_directory,
                                          const std::string& schema, const std::string& root_name,
                                          const WriterOptions& options) {
  Request request;
  request.operation = "Archive::BundleWriter::Create";
  request.requested = "start writing '" + target_directory + "' with schema '" + schema + "'";
  if (!IsIdentifier(schema)) {
    return Fail(Code::invalid_input, request, "the schema is not an identifier token");
  }
  if (!ValidateRelativePath(root_name).ok() || root_name.find('/') != std::string::npos ||
      root_name.size() < 5 || root_name.compare(root_name.size() - 4, 4, ".txt") != 0 ||
      root_name == kIndexName || root_name == kSealName) {
    return Fail(Code::invalid_input, request, "the root metadata name must be a plain '<name>.txt'");
  }
  auto impl = std::make_unique<Impl>();
  impl->schema = schema;
  impl->root_name = root_name;
  impl->options = options;
  impl->target = target_directory;
  while (impl->target.size() > 1 && impl->target.back() == '/') impl->target.pop_back();
  const std::size_t slash = impl->target.rfind('/');
  const std::string parent =
      slash == std::string::npos ? std::string(".") : (slash == 0 ? std::string("/") : impl->target.substr(0, slash));
  impl->target_name = slash == std::string::npos ? impl->target : impl->target.substr(slash + 1);
  if (impl->target_name.empty() || impl->target_name == "." || impl->target_name == "..") {
    return Fail(Code::invalid_input, request, "the target needs a directory name");
  }
  if (impl->target_name.find(kInProgressInfix) != std::string::npos) {
    return Fail(Code::invalid_input, request,
                std::string("the target name must not contain the in-progress infix '") + kInProgressInfix + "'");
  }
  impl->parent_fd = ::open(parent.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC);
  if (impl->parent_fd < 0) {
    return Fail(Code::io_failure, request, "cannot open the parent directory: " + ErrnoText(errno),
                FileWhere(parent));
  }
  // The target must not exist.  This early check only gives a prompt
  // refusal; the binding check is the no-replace rename in Publish.
  struct stat st;
  if (::fstatat(impl->parent_fd, impl->target_name.c_str(), &st, AT_SYMLINK_NOFOLLOW) == 0) {
    return Fail(Code::invalid_input, request, "the target already exists; an archive is never replaced",
                FileWhere(impl->target));
  }
  if (errno != ENOENT) {
    return Fail(Code::io_failure, request, "cannot examine the target: " + ErrnoText(errno),
                FileWhere(impl->target));
  }
  // C1: "Write to a fresh sibling temporary directory."  mkdir creates it or
  // fails; an existing entry is never adopted.
  bool created = false;
  int last_error = 0;
  for (unsigned attempt = 0; attempt < 16 && !created; ++attempt) {
    impl->temp_name = impl->target_name + kInProgressInfix + RandomSuffix(attempt);
    if (::mkdirat(impl->parent_fd, impl->temp_name.c_str(), 0777) == 0) {
      created = true;
    } else {
      last_error = errno;
      if (last_error != EEXIST) break;
    }
  }
  if (!created) {
    return Fail(Code::io_failure, request,
                "cannot create the temporary sibling directory: " + ErrnoText(last_error), FileWhere(parent));
  }
  impl->temp_path = (parent == "/" ? std::string("/") : parent + "/") + impl->temp_name;
  impl->temp_fd = ::openat(impl->parent_fd, impl->temp_name.c_str(),
                           O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC);
  if (impl->temp_fd < 0) {
    const int err = errno;
    ::unlinkat(impl->parent_fd, impl->temp_name.c_str(), AT_REMOVEDIR);
    impl->temp_path.clear();
    return Fail(Code::io_failure, request, "cannot open the temporary directory: " + ErrnoText(err));
  }
  return BundleWriter(std::move(impl));
}

Status BundleWriter::AddArray(const std::string& path, const ArrayRef& array) {
  Request request;
  request.operation = "Archive::BundleWriter::AddArray";
  request.requested = "add array record '" + path + "'";
  const Status usable = Usable(impl_.get(), request);
  if (!usable.ok()) return usable;
  Impl& w = *impl_;
  const Where where = FileWhere(path);

  IndexRow row;
  row.path = path;
  row.kind = Kind::array;
  row.dtype = array.dtype;
  row.shape = array.shape;
  row.unit = array.unit;
  row.sha256 = kZeroDigest;  // placeholder for the rule check; set after writing
  if (array.dtype == DType::utf8) {
    return w.Poison(Fail(Code::invalid_input, request, "an array cannot have dtype utf8", where));
  }
  Result<std::uint64_t> count = ElementCount(array.shape);
  if (!count.ok()) {
    return w.Poison(WithContext(AsInput(count.error()), request.operation, request.requested, where));
  }
  if (count.value() != array.count) {
    return w.Poison(Fail(Code::invalid_input, request,
                         "the shape " + FormatShape(array.shape) + " has " + FormatU64(count.value()) +
                             " elements but " + FormatU64(array.count) + " were supplied",
                         where));
  }
  const std::uint64_t size = DTypeSize(array.dtype);
  if (count.value() > std::numeric_limits<std::uint64_t>::max() / size) {
    return w.Poison(Fail(Code::invalid_input, request, "integer overflow in the byte count", where));
  }
  row.bytes = count.value() * size;
  const Status rules = ValidateIndexRow(row);  // path, suffix, unit, sizes
  if (!rules.ok()) {
    return w.Poison(WithContext(AsInput(rules.error()), request.operation, request.requested, where));
  }
  const Status fresh = CheckNewPath(w, path, request);
  if (!fresh.ok()) return w.Poison(fresh.error());
  if (array.data == nullptr) {
    return w.Poison(Fail(Code::invalid_input, request, "null data pointer", where));
  }
  if (array.dtype == DType::f64 && !HostBinary64Supported()) {
    return w.Poison(Fail(Code::unsupported, request, "this host does not store IEEE-754 binary64", where));
  }

  Result<int> fd = CreateFile(w, path, request);
  if (!fd.ok()) return w.Poison(fd.error());
  // Encode and write in bounded pieces; hash exactly the bytes written.
  const std::size_t total = static_cast<std::size_t>(count.value());
  const std::size_t piece = 1u << 16;  // elements per piece
  std::vector<unsigned char> buffer(static_cast<std::size_t>(size) * (total < piece ? total : piece));
  Sha256 hash;
  for (std::size_t done = 0; done < total;) {
    const std::size_t n = total - done < piece ? total - done : piece;
    switch (array.dtype) {
      case DType::f64:
        EncodeF64(static_cast<const double*>(array.data) + done, n, buffer.data());
        break;
      case DType::u64:
        EncodeU64(static_cast<const std::uint64_t*>(array.data) + done, n, buffer.data());
        break;
      case DType::u32:
        EncodeU32(static_cast<const std::uint32_t*>(array.data) + done, n, buffer.data());
        break;
      case DType::u8: {
        const unsigned char* in = static_cast<const unsigned char*>(array.data) + done;
        for (std::size_t i = 0; i < n; ++i) buffer[i] = in[i];
        break;
      }
      case DType::utf8:
        break;  // excluded above
    }
    const std::size_t bytes = n * static_cast<std::size_t>(size);
    hash.Update(buffer.data(), bytes);
    const Status put = WriteAll(fd.value(), buffer.data(), bytes, request, path);
    if (!put.ok()) {
      ::close(fd.value());
      return w.Poison(put.error());
    }
    done += n;
  }
  const Status done = FinishFile(fd.value(), path, request);
  if (!done.ok()) return w.Poison(done.error());
  row.sha256 = DigestHex(hash.Finish());
  w.rows[path] = row;
  return Status::Ok();
}

Status BundleWriter::AddText(const std::string& path, Kind kind, const std::string& bytes) {
  Request request;
  request.operation = "Archive::BundleWriter::AddText";
  request.requested = "add " + std::string(KindName(kind)) + " record '" + path + "'";
  const Status usable = Usable(impl_.get(), request);
  if (!usable.ok()) return usable;
  Impl& w = *impl_;
  const Where where = FileWhere(path);
  if (kind == Kind::array) {
    return w.Poison(Fail(Code::invalid_input, request, "an array is added with AddArray", where));
  }
  IndexRow row;
  row.path = path;
  row.kind = kind;
  row.dtype = DType::utf8;
  row.unit = "-";
  row.bytes = bytes.size();
  row.sha256 = Sha256Hex(bytes);
  const Status rules = ValidateIndexRow(row);
  if (!rules.ok()) {
    return w.Poison(WithContext(AsInput(rules.error()), request.operation, request.requested, where));
  }
  // The same content rules the reader applies to this kind of record.
  Status content;
  if (kind == Kind::meta) {
    Result<Metadata> parsed = ParseMetadata(bytes);
    if (!parsed.ok()) content = parsed.error();
  } else if (kind == Kind::table) {
    content = ValidateTable(bytes);
  } else {
    content = ValidateTextRecord(bytes);
  }
  if (!content.ok()) {
    return w.Poison(WithContext(AsInput(content.error()), request.operation, request.requested, where));
  }
  const Status fresh = CheckNewPath(w, path, request);
  if (!fresh.ok()) return w.Poison(fresh.error());
  const Status put = WriteWholeFile(w, path, bytes, request);
  if (!put.ok()) return w.Poison(put.error());
  w.rows[path] = row;
  return Status::Ok();
}

Status BundleWriter::AddMetadata(const std::string& path, const Metadata& metadata) {
  return AddText(path, Kind::meta, metadata.Format());
}

std::vector<IndexRow> BundleWriter::Rows() const {
  std::vector<IndexRow> rows;
  if (impl_ == nullptr) return rows;
  rows.reserve(impl_->rows.size());
  for (const auto& entry : impl_->rows) rows.push_back(entry.second);
  return rows;
}

Result<std::string> BundleWriter::Publish(
    const std::function<Result<Metadata>(const std::string& index_digest)>& make_root) {
  Request request;
  request.operation = "Archive::BundleWriter::Publish";
  request.requested = "seal and publish '" + (impl_ ? impl_->target : std::string()) + "'";
  const Status usable = Usable(impl_.get(), request);
  if (!usable.ok()) return usable.error();
  Impl& w = *impl_;
  const std::vector<IndexRow> rows = Rows();

  // --- check what was written (C1: "Close, sync and check files") ------------
  std::set<std::string> files;
  const Status tree = CheckTree(w, w.temp_fd, "", &files, request);
  if (!tree.ok()) return w.Poison(tree.error());
  for (const IndexRow& row : rows) {
    if (files.count(row.path) == 0) {
      return w.Poison(Fail(Code::io_failure, request, "a written file disappeared", FileWhere(row.path)));
    }
    std::string digest;
    const Status check = HashFileAt(w.temp_fd, row.path, row.bytes, &digest, request);
    if (!check.ok()) return w.Poison(check.error());
    if (digest != row.sha256) {
      return w.Poison(Fail(Code::io_failure, request,
                           "the file read back hashes to " + digest + ", not to " + row.sha256,
                           FileWhere(row.path)));
    }
  }

  // --- inventory ----------------------------------------------------------------
  Result<std::string> index = FormatIndex(rows, w.root_name);
  if (!index.ok()) {
    return w.Poison(WithContext(AsInput(index.error()), request.operation, request.requested,
                                FileWhere(kIndexName)));
  }
  // Self-check: the strict parser must accept the inventory and return it.
  Result<std::vector<IndexRow>> reparsed = ParseIndex(index.value(), w.root_name);
  if (!reparsed.ok() || reparsed.value() != rows) {
    return w.Poison(Fail(Code::io_failure, request, "internal: the inventory does not parse back to itself",
                         FileWhere(kIndexName)));
  }
  const Status index_written = WriteWholeFile(w, kIndexName, index.value(), request);
  if (!index_written.ok()) return w.Poison(index_written.error());
  const std::string index_digest = Sha256Hex(index.value());

  // --- root metadata --------------------------------------------------------------
  Result<Metadata> root = make_root(index_digest);
  if (!root.ok()) {
    return w.Poison(WithContext(AsInput(root.error()), request.operation, request.requested,
                                FileWhere(w.root_name)));
  }
  Result<std::string> schema = root.value().GetIdentifier("schema");
  Result<std::string> recorded = root.value().GetDigest("index_digest");
  if (!schema.ok() || schema.value() != w.schema || !recorded.ok() || recorded.value() != index_digest) {
    return w.Poison(Fail(Code::invalid_input, request,
                         "the root metadata must carry this bundle's schema and the index digest it was given",
                         FileWhere(w.root_name)));
  }
  const std::string root_bytes = root.value().Format();
  Result<Metadata> root_back = ParseMetadata(root_bytes);
  if (!root_back.ok() || root_back.value().Format() != root_bytes) {
    return w.Poison(Fail(Code::io_failure, request, "internal: the root metadata does not parse back to itself",
                         FileWhere(w.root_name)));
  }
  const Status root_written = WriteWholeFile(w, w.root_name, root_bytes, request);
  if (!root_written.ok()) return w.Poison(root_written.error());

  // --- seal (C1: "The seal contains that 64-character lowercase hex string
  // followed by LF") ----------------------------------------------------------------
  const std::string identity = Sha256Hex(root_bytes);
  const Status seal_written = WriteWholeFile(w, kSealName, identity + "\n", request);
  if (!seal_written.ok()) return w.Poison(seal_written.error());

  // --- make the directory entries durable ---------------------------------------------
  for (const std::string& dir : w.directories) {
    const Status synced = SyncDirectoryAt(w.temp_fd, dir, request);
    if (!synced.ok()) return w.Poison(synced.error());
  }
  if (::fsync(w.temp_fd) != 0) {
    return w.Poison(Fail(Code::io_failure, request, "directory sync failed: " + ErrnoText(errno)));
  }

  // --- publish (only after the seal is complete) ----------------------------------------
  const Status renamed = PublishRename(w, request);
  if (!renamed.ok()) return w.Poison(renamed.error());
  w.published = true;
  ::close(w.temp_fd);
  w.temp_fd = -1;
  w.temp_path.clear();
  if (::fsync(w.parent_fd) != 0) {
    // The archive is published and complete; only the durability of the new
    // directory entry could not be confirmed.
    w.failed = true;
    w.first_error = Fail(Code::io_failure, request,
                         "the archive was published but the parent directory could not be synced: " +
                             ErrnoText(errno),
                         FileWhere(w.target));
    return w.first_error;
  }
  return identity;
}

Result<std::string> BundleWriter::Publish(const Metadata& fields) {
  Request request;
  request.operation = "Archive::BundleWriter::Publish";
  request.requested = "seal and publish '" + (impl_ ? impl_->target : std::string()) + "'";
  const Status usable = Usable(impl_.get(), request);
  if (!usable.ok()) return usable.error();
  if (fields.Has("schema") || fields.Has("index_digest")) {
    return impl_->Poison(Fail(Code::invalid_input, request,
                              "'schema' and 'index_digest' are written by the bundle writer"));
  }
  const std::string schema = impl_->schema;
  return Publish([&fields, &schema](const std::string& index_digest) -> Result<Metadata> {
    Metadata root = fields;
    Status s = root.SetIdentifier("schema", schema);
    if (!s.ok()) return s.error();
    s = root.SetDigest("index_digest", index_digest);
    if (!s.ok()) return s.error();
    return root;
  });
}

void BundleWriter::Abandon() {
  if (impl_ == nullptr || impl_->published) return;
  Request request{"Archive::BundleWriter::Abandon", "abandon '" + impl_->target + "'"};
  impl_->Poison(Fail(Code::invalid_input, request, "the writer was abandoned"));
}

const std::string& BundleWriter::target_directory() const { return impl_->target; }
const std::string& BundleWriter::temporary_directory() const { return impl_->temp_path; }
bool BundleWriter::published() const { return impl_ != nullptr && impl_->published; }
bool BundleWriter::failed() const { return impl_ == nullptr || impl_->failed; }

// ---------------------------------------------------------------------------
// SeriesWriter
// ---------------------------------------------------------------------------
struct SeriesWriter::Impl {
  explicit Impl(BundleWriter&& writer) : bundle(std::move(writer)) {}
  BundleWriter bundle;
  SeriesInfo info;                    // completed at Publish
  std::vector<RecordRule> cut_rules;  // normative records of one cut
  std::string grid_digest;
  std::string last_digest = kZeroDigest;
  bool have_previous = false;
  CutInfo previous;
  double first_elapsed_s = 0.0;
  std::uint64_t cuts = 0;
  bool failed = false;
  Error first_error;

  Error Poison(const Error& error) {
    if (!failed) {
      failed = true;
      first_error = error;
    }
    bundle.Abandon();  // nothing of a failed series is ever published
    return error;
  }
};

SeriesWriter::SeriesWriter(std::unique_ptr<Impl> impl) : impl_(std::move(impl)) {}
SeriesWriter::SeriesWriter(SeriesWriter&& other) noexcept = default;
SeriesWriter& SeriesWriter::operator=(SeriesWriter&& other) noexcept = default;
SeriesWriter::~SeriesWriter() = default;

Result<SeriesWriter> SeriesWriter::Create(const std::string& target_directory,
                                          const SeriesHeader& header, const std::string& config_text,
                                          const std::vector<double>& r_face_m,
                                          const std::vector<double>& theta_face_rad,
                                          const WriterOptions& options) {
  Request request;
  request.operation = "Archive::SeriesWriter::Create";
  request.requested = "start writing series '" + target_directory + "'";

  // Everything is validated before a directory is created.
  SeriesInfo info;
  info.run_id = header.run_id;
  info.code_revision = header.code_revision;
  info.code_tree_digest = header.code_tree_digest;
  info.compiler = header.compiler;
  info.geometry = header.geometry;
  info.basis = header.basis;
  info.frame = header.frame;
  info.origin = header.origin;
  info.clock = header.clock;
  info.conversion = header.conversion;
  info.triad = header.triad;
  info.handedness = header.handedness;
  info.nr = header.nr;
  info.ntheta = header.ntheta;
  info.tag_names = header.tag_names;
  info.gamma = header.gamma;
  info.mu0_H_m = header.mu0_H_m;
  info.potential = header.potential;
  info.eos = header.eos;
  info.composition = header.composition;
  info.capabilities = header.capabilities;
  // Placeholders for the members the writer computes; replaced at Publish.
  info.index_digest = kZeroDigest;
  info.config_digest = kZeroDigest;
  info.cuts = 1;
  info.coverage_begin_s = 0.0;
  info.coverage_end_s = 0.0;
  const Status header_ok = ValidateSeriesInfo(info);
  if (!header_ok.ok()) {
    return WithContext(AsInput(header_ok.error()), request.operation, request.requested,
                       FileWhere(kSeriesRootName));
  }
  // C1: "config.txt -- resolved, versioned input": strict key=value text
  // that names its version in a `schema` key (strict reading).
  Result<Metadata> config = ParseMetadata(config_text);
  if (!config.ok()) {
    return WithContext(AsInput(config.error()), request.operation, request.requested, FileWhere("config.txt"));
  }
  Result<std::string> version = config.value().GetIdentifier("schema");
  if (!version.ok()) {
    return WithContext(AsInput(version.error()), request.operation, request.requested, FileWhere("config.txt"));
  }
  // C2: grid/r_face_m (Nr+1), grid/theta_face_rad (Ntheta+1).
  if (r_face_m.size() != header.nr + 1 || theta_face_rad.size() != header.ntheta + 1) {
    return Fail(Code::invalid_input, request,
                "the grid needs Nr+1 = " + FormatU64(header.nr + 1) + " radial and Ntheta+1 = " +
                    FormatU64(header.ntheta + 1) + " angular faces, got " + FormatU64(r_face_m.size()) +
                    " and " + FormatU64(theta_face_rad.size()),
                FileWhere("grid"));
  }
  const Status grid_ok = ValidateGridCoordinates(r_face_m, theta_face_rad);
  if (!grid_ok.ok()) {
    return WithContext(grid_ok.error(), request.operation, request.requested, FileWhere("grid"));
  }

  Result<BundleWriter> bundle = BundleWriter::Create(target_directory, kSeriesSchema, kSeriesRootName, options);
  if (!bundle.ok()) {
    Error e = bundle.error();
    e.operation = request.operation;
    return e;
  }
  auto impl = std::make_unique<Impl>(std::move(bundle.value()));
  impl->info = info;
  impl->cut_rules = CutRecordRules(info);
  Status s = impl->bundle.AddText("config.txt", Kind::config, config_text);
  const std::vector<RecordRule> grid_rules = GridRecordRules(info);
  if (s.ok()) {
    s = impl->bundle.AddArray(grid_rules[0].file_name,
                              ArrayRef::F64("", grid_rules[0].shape, grid_rules[0].unit, r_face_m));
  }
  if (s.ok()) {
    s = impl->bundle.AddArray(grid_rules[1].file_name,
                              ArrayRef::F64("", grid_rules[1].shape, grid_rules[1].unit, theta_face_rad));
  }
  if (!s.ok()) return s.error();  // the bundle writer already removed its directory
  const std::vector<IndexRow> rows = impl->bundle.Rows();
  impl->grid_digest = RowsDigest(rows, "grid/");
  for (const IndexRow& row : rows) {
    if (row.path == "config.txt") impl->info.config_digest = row.sha256;
  }
  return SeriesWriter(std::move(impl));
}

Status SeriesWriter::AppendCut(const CutHeader& header, const std::vector<ArrayRef>& arrays,
                               const std::string& ledger_tsv) {
  Request request;
  request.operation = "Archive::SeriesWriter::AppendCut";
  request.requested = "append cut " + FormatU64(header.ordinal);
  if (impl_ == nullptr) return Fail(Code::invalid_input, request, "the writer was moved from");
  Impl& w = *impl_;
  if (w.failed) return w.first_error;
  if (w.bundle.published()) return Fail(Code::invalid_input, request, "the series is already published");
  Where where;
  where.cut = static_cast<std::int64_t>(header.ordinal);

  // --- epoch.txt ---------------------------------------------------------------
  if (header.ordinal != w.cuts) {
    return w.Poison(Fail(Code::generation_conflict, request,
                         "cuts are appended in order: the next ordinal is " + FormatU64(w.cuts), where));
  }
  CutInfo cut;
  cut.ordinal = header.ordinal;
  cut.elapsed_s = header.elapsed_s;
  cut.origin = w.info.origin;
  cut.accepted_steps = header.accepted_steps;
  cut.generation = header.generation;
  cut.predecessor_digest = w.last_digest;  // zero digest for the first cut (C2)
  cut.grid_digest = w.grid_digest;
  cut.scope = header.scope;
  cut.capability_mask = header.capability_mask;
  cut.dt_s = header.dt_s;
  cut.cfl = header.cfl;
  cut.min_rho_kg_m3 = header.min_rho_kg_m3;
  cut.min_p_Pa = header.min_p_Pa;
  cut.max_div_b_residual = header.max_div_b_residual;
  cut.fallbacks_total = header.fallbacks_total;
  cut.rejections_total = header.rejections_total;
  where.file = CutRecordPath(cut.ordinal, "epoch.txt");
  Result<Metadata> epoch = FormatCutMetadata(cut, w.info.capabilities.size());
  if (!epoch.ok()) {
    return w.Poison(WithContext(AsInput(epoch.error()), request.operation, request.requested, where));
  }
  // E4: a stale generation or a rejected state must not be published.
  const Status lineage = w.have_previous ? ValidateCutSuccession(w.previous, w.last_digest, cut)
                                         : ValidateFirstCut(cut);
  if (!lineage.ok()) {
    return w.Poison(WithContext(lineage.error(), request.operation, request.requested, where));
  }

  // --- arrays: exactly the normative names, dtypes, shapes and units (C2) -------
  std::map<std::string, const RecordRule*> rule_of;  // array name -> rule
  for (const RecordRule& rule : w.cut_rules) {
    if (rule.kind == Kind::array) rule_of[rule.file_name.substr(0, rule.file_name.size() - 4)] = &rule;
  }
  std::set<std::string> supplied;
  for (const ArrayRef& array : arrays) {
    where.file = CutRecordPath(cut.ordinal, array.name + ".bin");
    const auto rule_at = rule_of.find(array.name);
    if (rule_at == rule_of.end()) {
      return w.Poison(Fail(Code::invalid_input, request,
                           "'" + array.name + "' is not an array name of amhd-series-1 for this series",
                           where));
    }
    const RecordRule& rule = *rule_at->second;
    if (!supplied.insert(array.name).second) {
      return w.Poison(Fail(Code::invalid_input, request, "array '" + array.name + "' is supplied twice", where));
    }
    if (array.dtype != rule.dtype || array.shape != rule.shape || array.unit != rule.unit) {
      return w.Poison(Fail(Code::invalid_input, request,
                           "array '" + array.name + "' is " + DTypeName(array.dtype) + " shape " +
                               FormatShape(array.shape) + " unit " + array.unit +
                               " but amhd-series-1 requires " + DTypeName(rule.dtype) + " shape " +
                               FormatShape(rule.shape) + " unit " + rule.unit,
                           where));
    }
    Result<std::uint64_t> count = ElementCount(array.shape);
    if (!count.ok() || count.value() != array.count || array.data == nullptr) {
      return w.Poison(Fail(Code::invalid_input, request,
                           "array '" + array.name + "' does not supply exactly the elements of its shape",
                           where));
    }
    const Status content = ValidateSeriesArrayContent(rule.file_name, array.dtype, array.data, array.count);
    if (!content.ok()) {
      return w.Poison(WithContext(AsInput(content.error()), request.operation, request.requested, where));
    }
  }
  for (const RecordRule& rule : w.cut_rules) {
    if (rule.kind != Kind::array || !rule.required) continue;
    const std::string name = rule.file_name.substr(0, rule.file_name.size() - 4);
    if (supplied.count(name) == 0) {
      where.file = CutRecordPath(cut.ordinal, rule.file_name);
      return w.Poison(Fail(Code::invalid_input, request, "required array '" + name + "' is missing", where));
    }
  }
  where.file = CutRecordPath(cut.ordinal, "ledger.tsv");
  const Status ledger = ValidateTable(ledger_tsv);
  if (!ledger.ok()) {
    return w.Poison(WithContext(AsInput(ledger.error()), request.operation, request.requested, where));
  }

  // --- write (nothing of this cut was written before this point) ----------------
  Status s = w.bundle.AddText(CutRecordPath(cut.ordinal, "epoch.txt"), Kind::meta, epoch.value().Format());
  for (std::size_t i = 0; s.ok() && i < arrays.size(); ++i) {
    s = w.bundle.AddArray(CutRecordPath(cut.ordinal, arrays[i].name + ".bin"), arrays[i]);
  }
  if (s.ok()) s = w.bundle.AddText(CutRecordPath(cut.ordinal, "ledger.tsv"), Kind::table, ledger_tsv);
  if (!s.ok()) return w.Poison(s.error());

  // C2: "Compute the cut digest over its sorted index rows including
  // terminating LFs."
  w.last_digest = RowsDigest(w.bundle.Rows(), CutDirectory(cut.ordinal) + "/");
  if (!w.have_previous) w.first_elapsed_s = cut.elapsed_s;
  w.previous = cut;
  w.have_previous = true;
  ++w.cuts;
  return Status::Ok();
}

Status SeriesWriter::AddTrackTable(const std::string& name, const std::string& tsv) {
  Request request;
  request.operation = "Archive::SeriesWriter::AddTrackTable";
  request.requested = "add track table '" + name + "'";
  if (impl_ == nullptr) return Fail(Code::invalid_input, request, "the writer was moved from");
  Impl& w = *impl_;
  if (w.failed) return w.first_error;
  if (name != "surfaces" && name != "limits") {
    return w.Poison(Fail(Code::invalid_input, request,
                         "amhd-series-1 defines only tracks/surfaces.tsv and tracks/limits.tsv"));
  }
  const Status s = w.bundle.AddText("tracks/" + name + ".tsv", Kind::table, tsv);
  if (!s.ok()) return w.Poison(s.error());
  return Status::Ok();
}

Result<std::string> SeriesWriter::Publish() {
  Request request;
  request.operation = "Archive::SeriesWriter::Publish";
  request.requested = "seal and publish series '" + (impl_ ? impl_->bundle.target_directory() : std::string()) + "'";
  if (impl_ == nullptr) return Fail(Code::invalid_input, request, "the writer was moved from");
  Impl& w = *impl_;
  if (w.failed) return w.first_error;
  if (w.bundle.published()) return Fail(Code::invalid_input, request, "the series is already published");
  // §14: "Only publish complete epochs."  A series without a cut covers
  // nothing and is not published.
  if (w.cuts == 0) {
    return w.Poison(Fail(Code::invalid_input, request, "a series needs at least one cut"));
  }
  w.info.cuts = w.cuts;
  w.info.coverage_begin_s = w.first_elapsed_s;
  w.info.coverage_end_s = w.previous.elapsed_s;
  // Self-check with the function the reader uses: the inventory must be
  // exactly the normative record set.
  Result<SeriesLayout> layout = ValidateSeriesInventory(w.bundle.Rows(), w.info);
  if (!layout.ok()) {
    return w.Poison(WithContext(AsInput(layout.error()), request.operation, request.requested,
                                FileWhere(kIndexName)));
  }
  SeriesInfo info = w.info;
  Result<std::string> identity = w.bundle.Publish([&info](const std::string& index_digest) {
    info.index_digest = index_digest;
    return FormatSeriesRoot(info);
  });
  if (!identity.ok()) {
    w.failed = true;
    w.first_error = identity.error();
    return identity.error();
  }
  return identity;
}

void SeriesWriter::Abandon() {
  if (impl_ == nullptr || impl_->bundle.published()) return;
  Request request{"Archive::SeriesWriter::Abandon", "abandon series '" + impl_->bundle.target_directory() + "'"};
  impl_->Poison(Fail(Code::invalid_input, request, "the writer was abandoned"));
}

std::uint64_t SeriesWriter::cut_count() const { return impl_->cuts; }
const std::string& SeriesWriter::last_cut_digest() const { return impl_->last_digest; }
const std::string& SeriesWriter::grid_digest() const { return impl_->grid_digest; }
const std::string& SeriesWriter::target_directory() const { return impl_->bundle.target_directory(); }
const std::string& SeriesWriter::temporary_directory() const { return impl_->bundle.temporary_directory(); }
bool SeriesWriter::published() const { return impl_ != nullptr && impl_->bundle.published(); }
bool SeriesWriter::failed() const { return impl_ == nullptr || impl_->failed; }

}  // namespace AMPS::MHD::Archive
