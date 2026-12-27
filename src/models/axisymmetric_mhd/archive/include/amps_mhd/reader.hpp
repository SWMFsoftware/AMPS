// amps_mhd/reader.hpp
//
// Strict READ-ONLY reader of sealed archives (proposal v3, Appendix C1-C3,
// §14 "Contract for an accepted epoch", E4 negative tests).
//
// Dependency rule (§3.1): this library depends on the codec (schema.hpp) and
// on status.hpp only.  It has zero dependency on the writer, the solver, the
// problem packs, the configuration parser, MPI or any application global,
// and it never creates, modifies, renames or removes a file.  The test
// `archive.reader_independence` checks both statements on the built
// binaries.
//
// What Open verifies before it returns anything (all of it, every time)
//   1. the directory is a real directory (not a symbolic link), is not a
//      writer's in-progress directory and contains SEALED;
//   2. SEALED is exactly 64 lowercase hex characters and LF and equals the
//      SHA-256 of the exact bytes of the root metadata file (the identity);
//   3. the identity equals the caller's out-of-band `expected_digest` (C1:
//      "Explicitly supply the expected identity out of band");
//   4. the root metadata obeys every metadata rule and its `schema` equals
//      `required_schema`;
//   5. the SHA-256 of index.tsv equals the root's `index_digest`, and the
//      inventory obeys every inventory rule (no absolute path, no parent
//      traversal, no duplicate, sorted, no overflow, byte counts consistent);
//   6. the directory tree is exactly the inventory: every listed file exists
//      as a regular file of the listed size, and there is no unindexed file,
//      no unindexed directory, no symbolic link and no special file anywhere.
// Series::Open additionally verifies (hash-checking each record it reads)
//   7. series.txt against the closed key set and value rules of
//      amhd-series-1, and the inventory against the normative C2 records;
//   8. config.txt (hash, `config_digest`, strict key=value syntax, a `schema`
//      key), the two grid records and the face coordinates;
//   9. every epoch.txt and the lineage of the cuts: ordinals 0..N-1, zero
//      predecessor digest for the first cut, each predecessor digest equal
//      to the preceding cut's digest, strictly increasing elapsed time,
//      generation and accepted step count, one grid digest, one origin, and
//      the declared coverage.
// Array payloads of the cuts are NOT read by Open.  Each is hash-checked when
// it is first selected, BEFORE its data is handed out (C1: "Hash-check the
// selected records before providing any field-line data"); VerifyAll checks
// every record.
//
// Error classes (Code, status.hpp).  `detail` always states what was
// requested, what is wrong and where (file, record, cut ordinal):
//   invalid_input        the caller's request is unusable: malformed expected
//                        digest, empty or reversed time interval, a directory
//                        that is not a sealed archive (no SEALED record, or a
//                        writer's in-progress name)
//   io_failure           the operating system refused access (other than a
//                        missing file inside the archive)
//   corrupt              the stored bytes are malformed, do not match their
//                        hash, or the tree does not match the inventory
//   unsupported          well-formed, but a schema version or enumeration
//                        token this reader does not implement
//   generation_conflict  well-formed and hash-consistent, but the identity or
//                        lineage is not the requested one: identity differs
//                        from the expected digest, broken predecessor chain,
//                        stale generation, other grid or origin
//   missing_coverage     the requested interval, capability, record or cut is
//                        not available
//   nonphysical          a value outside its physical range (non-finite
//                        element, magnetic flux imbalance above the limit)
//
// Thread safety and state: no global state.  Bundle, Series and Window are
// cheap handles to shared immutable state; the only mutable member is the
// bounded array cache, which belongs to one reader and is protected by its
// own mutex.  Arrays are returned as shared pointers to immutable objects
// and stay valid after eviction and after the reader is destroyed.
#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/schema.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Archive {

struct ReaderOptions {
  // Upper bound of the decoded array bytes kept by one reader's cache.  The
  // least recently used arrays are dropped first.  An array larger than the
  // bound is verified and returned but not kept.  0 disables caching.
  std::uint64_t cache_bytes = 64ull << 20;
  // A single array record larger than this is refused before allocation.
  std::uint64_t max_array_bytes = 16ull << 30;
};

// One decoded, verified, immutable array.  Exactly one of the typed accessors
// returns a non-null pointer, selected by dtype().  Element order is C order,
// last index fastest (A2: cell k = i*Ntheta + j).
class Array {
 public:
  const std::string& path() const { return path_; }
  DType dtype() const { return dtype_; }
  const std::vector<std::uint64_t>& shape() const { return shape_; }
  const std::string& unit() const { return unit_; }
  std::uint64_t count() const { return count_; }

  const std::vector<double>* f64() const { return dtype_ == DType::f64 ? &f64_ : nullptr; }
  const std::vector<std::uint64_t>* u64() const { return dtype_ == DType::u64 ? &u64_ : nullptr; }
  const std::vector<std::uint32_t>* u32() const { return dtype_ == DType::u32 ? &u32_ : nullptr; }
  const std::vector<std::uint8_t>* u8() const { return dtype_ == DType::u8 ? &u8_ : nullptr; }

 private:
  friend struct ArrayAccess;  // construction is private to the reader
  std::string path_;
  DType dtype_ = DType::f64;
  std::vector<std::uint64_t> shape_;
  std::string unit_;
  std::uint64_t count_ = 0;
  std::vector<double> f64_;
  std::vector<std::uint64_t> u64_;
  std::vector<std::uint32_t> u32_;
  std::vector<std::uint8_t> u8_;
};
using ArrayPtr = std::shared_ptr<const Array>;
using TextPtr = std::shared_ptr<const std::string>;

struct CacheStats {
  std::uint64_t entries = 0;    // arrays currently kept
  std::uint64_t bytes = 0;      // their decoded size, <= ReaderOptions::cache_bytes
  std::uint64_t hits = 0;       // requests served from the cache
  std::uint64_t misses = 0;     // requests that read and hash-checked a file
  std::uint64_t evictions = 0;  // arrays dropped to respect the bound
};

// ---------------------------------------------------------------------------
// Generic sealed bundle
// ---------------------------------------------------------------------------
class Bundle {
 public:
  // Steps 1-6 of the header comment.  `root_name` is the root metadata file
  // name (e.g. "series.txt"); `expected_digest` the identity the caller
  // obtained out of band; `required_schema` the exact schema token.
  static Result<Bundle> Open(const std::string& directory, const std::string& root_name,
                             const std::string& expected_digest, const std::string& required_schema,
                             const ReaderOptions& options = ReaderOptions());

  const std::string& directory() const;
  const std::string& root_name() const;
  const std::string& identity() const;        // SHA-256 of the root metadata bytes
  const std::string& schema() const;
  const Metadata& root() const;               // strict-parsed root metadata
  const std::vector<IndexRow>& index() const;  // sorted inventory
  // Row of `path`, or null.
  const IndexRow* Find(const std::string& path) const;

  // Read one record.  The file is opened without following symbolic links,
  // its size is compared with the inventory before anything is allocated,
  // and its SHA-256 is compared with the inventory before the data is
  // returned.  ReadArray requires kind array; ReadText any text kind;
  // ReadMetadata kind meta (strict parse).
  Result<ArrayPtr> ReadArray(const std::string& path) const;
  Result<TextPtr> ReadText(const std::string& path) const;
  Result<Metadata> ReadMetadata(const std::string& path) const;

  CacheStats cache_stats() const;

  struct State;  // defined in reader.cpp

 private:
  friend class Series;
  friend class Window;
  Bundle() = default;  // only Open creates a bundle
  std::shared_ptr<State> state_;
};

// ---------------------------------------------------------------------------
// Geometry recomputed by the reader (C2: "Reader independently recomputes
// volumes, areas ...").  The formulas are written here from §5 of the
// proposal, independently of the solver:
//   V(i,j)       = (2 pi/3) (r_{i+1}^3 - r_i^3) (cos theta_j - cos theta_{j+1})
//   A_r(i,j)     = 2 pi r_i^2 (cos theta_j - cos theta_{j+1})
//   A_theta(i,j) = pi (r_{i+1}^2 - r_i^2) sin theta_j
//   A_phi(i,j)   = (1/2) (r_{i+1}^2 - r_i^2) (theta_{j+1} - theta_j)
// evaluated with factored differences ((a^3-b^3) = (a-b)(a^2+ab+b^2),
// cos a - cos b = 2 sin((a+b)/2) sin((b-a)/2)) so that thin cells and cells
// next to the axis lose no digits.  A_theta is exactly zero on the axis
// (theta_j equal to 0 or to the binary64 nearest pi).  Units: m, rad, m^3,
// m^2.  Angular index fastest in every array.
// ---------------------------------------------------------------------------
struct Geometry {
  std::uint64_t nr = 0;
  std::uint64_t ntheta = 0;
  std::vector<double> r_face_m;        // Nr+1
  std::vector<double> theta_face_rad;  // Ntheta+1
  std::vector<double> volume_m3;       // Nr x Ntheta,      k = i*Ntheta + j
  std::vector<double> area_r_m2;       // (Nr+1) x Ntheta,  k = i*Ntheta + j
  std::vector<double> area_theta_m2;   // Nr x (Ntheta+1),  k = i*(Ntheta+1) + j
  std::vector<double> area_phi_m2;     // Nr x Ntheta,      k = i*Ntheta + j
};

// What a consumer intends to use in a time window (C3 `uses`).  Every cut of
// the window must provide all of it.
struct Uses {
  // Names from SeriesInfo::capabilities; the bit of each must be set in the
  // capability mask of every selected cut.
  std::vector<std::string> capabilities;
  // Array names without suffix ("rho", "B", ...).  The normative sources of
  // truth are always present; listing an optional cache makes it mandatory.
  std::vector<std::string> arrays;
  // If not empty, every selected cut must have exactly this scope token.
  std::string scope;
};

// Magnetic flux imbalance of one cut, from flux_r and flux_theta only (§6:
// V D_B = Delta_r F_r + Delta_theta F_theta).  For cell (i,j)
//   signed sum S = [F_r(i+1,j) - F_r(i,j)] + [F_theta(i,j+1) - F_theta(i,j)]
//   scale      A = |F_r(i+1,j)| + |F_r(i,j)| + |F_theta(i,j+1)| + |F_theta(i,j)|
//   relative   |S| / A, and 0 when A = 0 (then S = 0 exactly).
// The record describes the cell with the largest relative value (the first
// such cell in storage order; cell (0,0) when the imbalance is zero
// everywhere).  Sums that overflow binary64 are refused (Code::nonphysical).
struct FluxImbalance {
  std::uint64_t ordinal = 0;
  double max_relative = 0.0;   // dimensionless
  std::uint64_t i = 0;         // radial cell index of the maximum
  std::uint64_t j = 0;         // angular cell index of the maximum
  double signed_sum_Wb = 0.0;  // S of that cell
  double scale_Wb = 0.0;       // A of that cell
};

// The two cuts that bracket an instant (left-closed, right-open).
struct Bracket {
  std::uint64_t lower = 0;   // ordinal with elapsed <= t
  std::uint64_t upper = 0;   // lower + 1, or lower for the final state
  double lower_s = 0.0;
  double upper_s = 0.0;
  bool final_state = false;  // t equals the last time of the series
};

// ---------------------------------------------------------------------------
// A validated time window (C3 `Series.cover`)
// ---------------------------------------------------------------------------
// Interval semantics (C3): cut k supports the half-open interval
// [t_k, t_{k+1}).  A window [begin_s, end_s) therefore needs every cut from
// the last one at or before begin_s to the first one at or after end_s.  The
// last time of the series is supported only as the final state: Locate(t)
// with t equal to end_s succeeds only when end_s is the last time.
// The window pins the metadata of its cuts; arrays are read on demand and are
// hash-checked before they are returned.
class Window {
 public:
  double begin_s() const;
  double end_s() const;
  std::uint64_t first_ordinal() const;
  std::uint64_t last_ordinal() const;
  // True when end_s equals the last time of the series.
  bool reaches_final_state() const;

  // Metadata of a cut of the window (missing_coverage outside it).
  Result<CutInfo> Cut(std::uint64_t ordinal) const;
  // Bracketing cuts of an instant inside the window.
  Result<Bracket> Locate(double epoch_s) const;
  // True when cut `ordinal` of the window holds array `name`.
  bool Has(std::uint64_t ordinal, const std::string& name) const;
  // Array `name` ("mass", "flux_r", "tag_mass_0", "rho", ...) of a cut of the
  // window: hash-checked, decoded, content-checked, immutable.
  Result<ArrayPtr> Read(std::uint64_t ordinal, const std::string& name) const;
  // ledger.tsv of a cut of the window (hash-checked, table rules).
  Result<TextPtr> Ledger(std::uint64_t ordinal) const;
  // Measure the flux imbalance of a cut of the window.
  Result<FluxImbalance> MeasureFluxImbalance(std::uint64_t ordinal) const;
  // Refuse (Code::nonphysical, Error::index = cell k) when the measured
  // maximum exceeds `limit`.  The limit is the caller's: none is built in.
  Status CheckFluxImbalance(std::uint64_t ordinal, double limit) const;

  struct State;  // defined in reader.cpp

 private:
  friend class Series;
  Window() = default;  // only Series::Cover creates a window
  std::shared_ptr<const State> state_;
};

// ---------------------------------------------------------------------------
// Whole-archive verification (amhd-inspect --verify-all)
// ---------------------------------------------------------------------------
struct VerifyOptions {
  // When true, a cut whose flux imbalance exceeds max_flux_imbalance fails
  // the verification.  When false the imbalance is measured and reported
  // only; the report then says that no gate was applied.
  bool gate_flux_imbalance = false;
  double max_flux_imbalance = 0.0;  // dimensionless, relative (see FluxImbalance)
};
struct CutVerification {
  CutInfo info;
  std::string digest;         // cut digest (C2)
  std::uint64_t records = 0;  // records hash-checked
  std::uint64_t bytes = 0;    // their size
  FluxImbalance flux;         // recomputed by the reader
};
struct VerifyReport {
  std::uint64_t records = 0;  // every inventory record, hash-checked
  std::uint64_t bytes = 0;
  std::vector<CutVerification> cuts;
  FluxImbalance worst_flux;   // largest over all cuts
  bool flux_gated = false;
  double flux_limit = 0.0;
};

// ---------------------------------------------------------------------------
// A sealed `amhd-series-1` archive (C3 `Reader.open`)
// ---------------------------------------------------------------------------
class Series {
 public:
  // Steps 1-9 of the header comment.  `required_schema` must be
  // "amhd-series-1" (kSeriesSchema): this reader implements no other.
  static Result<Series> Open(const std::string& directory, const std::string& expected_digest,
                             const std::string& required_schema,
                             const ReaderOptions& options = ReaderOptions());

  const Bundle& bundle() const;
  const std::string& identity() const;
  const SeriesInfo& info() const;
  const Geometry& geometry() const;
  const std::string& grid_digest() const;
  std::uint64_t cut_count() const;
  // Metadata and digest of cut `ordinal` (missing_coverage beyond the series).
  Result<CutInfo> Cut(std::uint64_t ordinal) const;
  Result<std::string> CutDigest(std::uint64_t ordinal) const;
  // Array names (without suffix) present in a cut, in inventory order.
  Result<std::vector<std::string>> CutArrays(std::uint64_t ordinal) const;

  // config.txt, hash-checked.
  Result<TextPtr> Config() const;

  // Validate full contiguous coverage of [begin_s, end_s) for `uses`.
  //   invalid_input     non-finite bound, end before begin, or an empty
  //                     interval that is not the final state
  //   missing_coverage  outside the covered times; a selected cut whose files
  //                     are no longer present with the inventoried size
  //                     ("A missing interior cut invalidates the interval");
  //                     a capability, array or scope of `uses` that a
  //                     selected cut does not provide
  // Cover(t_last, t_last) is the final-state window.
  Result<Window> Cover(double begin_s, double end_s, const Uses& uses) const;

  // Hash-check every record of the inventory, re-validate every text record,
  // decode and content-check every array and measure the flux imbalance of
  // every cut.  Stops at the first failure.
  Result<VerifyReport> VerifyAll(const VerifyOptions& options) const;

  struct State;  // defined in reader.cpp

 private:
  Series() = default;  // only Open creates a series
  std::shared_ptr<const State> state_;
};

}  // namespace AMPS::MHD::Archive
