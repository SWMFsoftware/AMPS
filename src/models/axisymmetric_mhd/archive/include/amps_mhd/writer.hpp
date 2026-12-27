// amps_mhd/writer.hpp
//
// Transactional writer of sealed archives (proposal v3, Appendix C1, C2, C5;
// §14 "Only publish complete epochs"; E4 "Write diagnostics from a rejected
// state").
//
// Dependency rule (§3.1): depends on the codec (schema.hpp) and status.hpp
// only -- not on the reader, the solver or MPI.  It re-reads and checks its
// own output with its own code.
//
// Transaction (C1, fourth bullet)
//   1. Create makes a FRESH sibling directory of the target,
//        <target>.amhd-partial.<16 hex>
//      (mkdir must create it; an existing name is never reused).  The target
//      itself must not exist.
//   2. Every record is written to a new file (O_EXCL), fsync'ed and closed.
//   3. Publish checks that the temporary tree is exactly the inventory,
//      re-reads every file and compares size and SHA-256, writes index.tsv,
//      the root metadata and SEALED (each fsync'ed and read back), and
//      fsyncs every directory.
//   4. Only then the temporary directory is renamed to the target, on the
//      same filesystem (same parent directory), atomically and WITHOUT
//      replacement:
//        * renameat2(..., RENAME_NOREPLACE) where the kernel and filesystem
//          support it; an existing target makes it fail with EEXIST;
//        * otherwise (ENOSYS/EINVAL/EOPNOTSUPP) the documented fallback:
//          mkdir(target) as an exclusive claim -- it fails if anything
//          exists there -- followed by rename(temporary, target), which
//          atomically replaces the EMPTY directory this writer just created.
//          A reader that looks in between sees a directory without SEALED
//          and refuses it.  A crash in between leaves that empty directory.
//      The parent directory is fsync'ed afterwards.
//   5. Any failure (invalid input, I/O error, refused publish) poisons the
//      writer: the temporary directory is removed, every later call returns
//      the first error, and nothing is ever published.  Destroying or
//      abandoning an unpublished writer removes the temporary directory.
// An interrupted process leaves only `<target>.amhd-partial.*`: it has no
// SEALED file until the very end and never has the target's name, and the
// reader refuses any directory with that infix in its name.
//
// Error classes (Code, status.hpp)
//   invalid_input        a name, shape, dtype, unit, value or call order the
//                        format does not allow; a target that already exists
//   generation_conflict  a cut that does not follow its predecessor: ordinal,
//                        elapsed time, generation or accepted step count not
//                        increasing (a stale or rejected state)
//   nonphysical          a non-finite element, a non-positive minimum
//   unsupported          a host that does not store IEEE-754 binary64
//   io_failure           the operating system refused an operation
//
// No global mutable state.  A writer object must be used from one thread at
// a time; different writers are independent.  MPI is out of scope: one
// process writes one archive.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/schema.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Archive {

enum class PublishMethod : std::uint8_t {
  // renameat2(RENAME_NOREPLACE); the mkdir-claim fallback only when the
  // system reports that it does not support the flag.
  automatic = 0,
  // Always use the mkdir-claim fallback (for filesystems known not to
  // support RENAME_NOREPLACE, and to test that path).
  mkdir_claim = 1
};

struct WriterOptions {
  PublishMethod publish = PublishMethod::automatic;
};

// A non-owning view of the values of one array in HOST representation.  The
// writer encodes them as little-endian bytes (schema.hpp).  The viewed
// memory must stay valid during the call it is passed to.
struct ArrayRef {
  // SeriesWriter: the normative array name without suffix ("mass", "flux_r",
  // "tag_mass_0", "rho", ...).  BundleWriter: ignored (the path is explicit).
  std::string name;
  DType dtype = DType::f64;
  std::vector<std::uint64_t> shape;  // C order, last index fastest
  std::string unit;                  // e.g. "kg", "Wb", "1"
  const void* data = nullptr;        // `count` elements of the type of `dtype`
  std::uint64_t count = 0;           // must equal the product of `shape`

  static ArrayRef F64(std::string name, std::vector<std::uint64_t> shape, std::string unit,
                      const double* values, std::uint64_t count);
  static ArrayRef F64(std::string name, std::vector<std::uint64_t> shape, std::string unit,
                      const std::vector<double>& values);
  static ArrayRef U64(std::string name, std::vector<std::uint64_t> shape, std::string unit,
                      const std::vector<std::uint64_t>& values);
  static ArrayRef U32(std::string name, std::vector<std::uint64_t> shape, std::string unit,
                      const std::vector<std::uint32_t>& values);
  static ArrayRef U8(std::string name, std::vector<std::uint64_t> shape, std::string unit,
                     const std::vector<std::uint8_t>& values);
};

// ---------------------------------------------------------------------------
// Generic sealed bundle (the container of a series and, later, of a restart
// payload -- C5).  The schema token and the root file name are the caller's;
// the bundle's identity is the SHA-256 of its root metadata file.
// ---------------------------------------------------------------------------
class BundleWriter {
 public:
  // Start a transaction for `target_directory` (must not exist; its parent
  // must).  `schema` is an identifier token; `root_name` a plain
  // "<name>.txt".
  static Result<BundleWriter> Create(const std::string& target_directory, const std::string& schema,
                                     const std::string& root_name,
                                     const WriterOptions& options = WriterOptions());
  BundleWriter(BundleWriter&& other) noexcept;
  BundleWriter& operator=(BundleWriter&& other) noexcept;
  BundleWriter(const BundleWriter&) = delete;
  BundleWriter& operator=(const BundleWriter&) = delete;
  ~BundleWriter();  // abandons an unpublished transaction

  // Add an array record at relative `path` (must end with ".bin").
  Status AddArray(const std::string& path, const ArrayRef& array);
  // Add a text record: kind meta (strict key=value text, ".txt"), table
  // (rectangular TSV, ".tsv") or config (plain text, ".txt").
  Status AddText(const std::string& path, Kind kind, const std::string& bytes);
  Status AddMetadata(const std::string& path, const Metadata& metadata);

  // The inventory so far, sorted by path.
  std::vector<IndexRow> Rows() const;

  // Seal and publish.  `make_root` receives the SHA-256 of index.tsv and
  // returns the COMPLETE root metadata, which must contain `schema` equal to
  // this bundle's schema and `index_digest` equal to the digest it was given.
  // Returns the identity (SHA-256 of the root metadata bytes).
  Result<std::string> Publish(
      const std::function<Result<Metadata>(const std::string& index_digest)>& make_root);
  // Convenience: `fields` must not contain `schema` or `index_digest`; both
  // are added.
  Result<std::string> Publish(const Metadata& fields);

  // Remove the temporary directory; the writer becomes unusable.  No effect
  // after a successful Publish.
  void Abandon();

  const std::string& target_directory() const;
  // The writer's private directory (empty once published or removed).
  const std::string& temporary_directory() const;
  bool published() const;
  bool failed() const;

  struct Impl;  // defined in writer.cpp

 private:
  explicit BundleWriter(std::unique_ptr<Impl> impl);
  std::unique_ptr<Impl> impl_;
};

// ---------------------------------------------------------------------------
// Series `amhd-series-1`
// ---------------------------------------------------------------------------
// The caller-supplied part of series.txt (see SeriesInfo in schema.hpp for
// the meaning of each member).  The writer fills in schema, index and
// configuration digests, the number of cuts and the coverage.
struct SeriesHeader {
  std::string run_id;
  std::string code_revision;
  std::string code_tree_digest;  // 64 lowercase hex
  std::string compiler;          // compiler and flags identifier (free text)
  std::string geometry = kGeometrySpherical;
  std::string basis = kBasisSpherical;
  std::string frame;
  std::string origin;            // exact physical origin of the clock
  std::string clock;
  std::string conversion = kConversionFixedInertial;
  std::array<double, 9> triad{{1, 0, 0, 0, 1, 0, 0, 0, 1}};  // row-major Q
  std::string handedness = kHandednessRight;
  std::uint64_t nr = 0;
  std::uint64_t ntheta = 0;
  std::vector<std::string> tag_names;
  double gamma = 0.0;
  double mu0_H_m = 0.0;          // [H/m]
  std::string potential;
  std::string eos;
  std::string composition;
  std::vector<std::string> capabilities;
};

// The caller-supplied part of epoch.txt (see CutInfo in schema.hpp).  The
// writer fills in the origin, the predecessor digest and the grid digest.
struct CutHeader {
  std::uint64_t ordinal = 0;          // must equal the number of cuts appended so far
  double elapsed_s = 0.0;             // [s] since the origin; strictly increasing
  std::uint64_t accepted_steps = 0;   // strictly increasing
  std::uint64_t generation = 0;       // generation of the ACCEPTED state; strictly increasing
  std::string scope;                  // identifier token
  std::uint64_t capability_mask = 0;  // bit i <-> SeriesHeader::capabilities[i]
  double dt_s = 0.0;                  // final accepted timestep [s]
  double cfl = 0.0;                   // its CFL number
  double min_rho_kg_m3 = 0.0;         // [kg/m^3], > 0
  double min_p_Pa = 0.0;              // [Pa], > 0
  double max_div_b_residual = 0.0;    // relative flux imbalance measured by the producer
  std::uint64_t fallbacks_total = 0;  // cumulative
  std::uint64_t rejections_total = 0;  // cumulative
};

class SeriesWriter {
 public:
  // Start a series for `target_directory`.  Writes config.txt (the resolved
  // configuration: strict key=value text with a `schema` key) and the grid
  // records grid/r_face_m.bin (Nr+1 values, m) and grid/theta_face_rad.bin
  // (Ntheta+1 values, rad) after validating them.
  static Result<SeriesWriter> Create(const std::string& target_directory, const SeriesHeader& header,
                                     const std::string& config_text,
                                     const std::vector<double>& r_face_m,
                                     const std::vector<double>& theta_face_rad,
                                     const WriterOptions& options = WriterOptions());
  SeriesWriter(SeriesWriter&& other) noexcept;
  SeriesWriter& operator=(SeriesWriter&& other) noexcept;
  SeriesWriter(const SeriesWriter&) = delete;
  SeriesWriter& operator=(const SeriesWriter&) = delete;
  ~SeriesWriter();

  // Append the next accepted cut.  `arrays` must contain every required
  // array of CutRecordRules (schema.hpp) and may contain the optional caches,
  // each with exactly the normative dtype, shape and unit and no other name;
  // `ledger_tsv` is the cut's ledger table.  Everything is validated before
  // the first byte of the cut is written.  The cut must follow its
  // predecessor (ValidateCutSuccession): a state whose generation did not
  // advance -- a rejected candidate -- is refused with generation_conflict.
  Status AppendCut(const CutHeader& header, const std::vector<ArrayRef>& arrays,
                   const std::string& ledger_tsv);

  // Optional track evidence (C2): `name` is "surfaces" or "limits"; the table
  // is stored as tracks/<name>.tsv and hashed.  Its columns are not
  // interpreted by this layer.
  Status AddTrackTable(const std::string& name, const std::string& tsv);

  // Seal and publish the complete series (at least one cut).  Returns the
  // archive identity to be recorded out of band.
  Result<std::string> Publish();
  void Abandon();

  std::uint64_t cut_count() const;
  // Digest of the last appended cut (the zero digest before the first one).
  const std::string& last_cut_digest() const;
  const std::string& grid_digest() const;
  const std::string& target_directory() const;
  const std::string& temporary_directory() const;
  bool published() const;
  bool failed() const;

  struct Impl;  // defined in writer.cpp

 private:
  explicit SeriesWriter(std::unique_ptr<Impl> impl);
  std::unique_ptr<Impl> impl_;
};

}  // namespace AMPS::MHD::Archive
