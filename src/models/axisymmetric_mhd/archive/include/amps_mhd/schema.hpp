// amps_mhd/schema.hpp
//
// Codec of the portable archive format `amhd-series-1` and of the generic
// sealed bundle underneath it (proposal v3, Appendix C1, C2 and C5).
//
// This header is the ONLY thing the archive reader (amps_mhd/reader.hpp) and
// the archive writer (amps_mhd/writer.hpp) have in common (proposal §3.1:
// "Reader and writer each depend on the schema").  Everything declared here
// is a pure function of bytes and values: the codec opens no file, holds no
// global mutable state, allocates only through the standard containers it
// returns, and never interprets stored data as code (C1: "Frozen files are
// data.  Never deserialize executable callbacks, opaque pointers, compiler
// structs or MPI layouts").
//
// ---------------------------------------------------------------------------
// The sealed bundle (generic layer; C1 directory layout, C5 container)
// ---------------------------------------------------------------------------
//   <directory>/
//     <payload files ...>      every one listed in index.tsv
//     index.tsv                the inventory (one row per payload file)
//     <root>.txt               root metadata; holds `schema` and `index_digest`
//     SEALED                   64 lowercase hex characters + LF
//
//   * "Only the root metadata and seal fall outside the inventory" (C1).  The
//     inventory cannot contain its own hash, so index.tsv is outside it as
//     well; its SHA-256 is the `index_digest` value of the root metadata.
//   * The bundle identity is the SHA-256 of the exact bytes of the root
//     metadata file.  SEALED contains that identity followed by one LF.
//   * A series (`amhd-series-1`) is a bundle whose root file is series.txt
//     and whose payload obeys the C2 rules below.  A restart payload (C5) is
//     another bundle with its own schema token, root file name and therefore
//     its own identity ("Checkpoint output has its own identity").
//
// ---------------------------------------------------------------------------
// Metadata files (C1, first bullet) -- every rule is enforced by ParseMetadata
// ---------------------------------------------------------------------------
//   * one `key=value` record per line; every line ends with LF (0x0A),
//     including the last one; CR is rejected anywhere (no CR-LF);
//   * keys are ASCII identifiers [A-Za-z_][A-Za-z0-9_]*, unique, in strictly
//     ascending bytewise order;
//   * a value is well-formed UTF-8 without any control character (so no tab
//     and no newline), without leading or trailing space;
//   * no blank lines, no comments, no byte-order mark;
//   * integers: decimal digits without sign and without padding
//     (0|[1-9][0-9]*), 0 .. 2^64-1;
//   * floating numbers: the C-locale "%.17g" rendering of a finite binary64
//     value and nothing else (see FormatF64); nan and inf are rejected;
//   * vectors: components separated by exactly one space;
//   * enumerations: versioned tokens; an unknown token is Code::unsupported.
//
// ---------------------------------------------------------------------------
// index.tsv (C1, second bullet) -- every rule is enforced by ParseIndex
// ---------------------------------------------------------------------------
//   header  path<TAB>kind<TAB>dtype<TAB>shape<TAB>unit<TAB>bytes<TAB>sha256<LF>
//   rows    seven tab-separated, non-empty fields, LF terminated, in strictly
//           ascending bytewise order of `path`
//   path    relative, '/'-separated, characters [A-Za-z0-9._-] per component;
//           no absolute path, no empty, "." or ".." component
//   kind    array | meta | table | config
//   dtype   f64 | u64 | u32 | u8 | utf8
//   shape   comma-separated positive extents (C order, last index fastest) or
//           `-` for text
//   unit    ASCII unit string without blanks, `1` for a pure number, `-` for
//           text
//   bytes   exact file size; for arrays it must equal product(shape) times
//           the element size, computed without integer overflow
//   sha256  64 lowercase hex characters: SHA-256 of the exact file bytes
//
// Raw arrays are little-endian IEEE-754 binary64 / unsigned 64 / unsigned 32
// / unsigned 8, in files with suffix `.bin` (C2).  The encoders and decoders
// below move bytes explicitly; they never copy a host struct.
//
// ---------------------------------------------------------------------------
// Failure behaviour
// ---------------------------------------------------------------------------
// Every function that can fail returns Result<T> or Status (status.hpp) and
// never throws except through std::bad_alloc.  The codec reports "bare"
// errors: `detail` states what is wrong.  Reader and writer add what was
// requested and where (file, record, cut ordinal) with WithContext.
// Classes used by the codec:
//   Code::corrupt              malformed bytes, structural violation
//   Code::unsupported          well-formed but an unknown version/enum token
//   Code::generation_conflict  well-formed records whose lineage is wrong
//                              (order, predecessor digest, grid, origin)
//   Code::nonphysical          a value outside its physical range
//   Code::invalid_input        a value that cannot be encoded at all
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Archive {

// ---------------------------------------------------------------------------
// Names and limits fixed by the format
// ---------------------------------------------------------------------------
inline constexpr const char* kSeriesSchema = "amhd-series-1";  // C1
inline constexpr const char* kSeriesRootName = "series.txt";   // C1 layout
inline constexpr const char* kIndexName = "index.tsv";         // C1 layout
inline constexpr const char* kSealName = "SEALED";             // C1 layout
inline constexpr const char* kIndexHeader = "path\tkind\tdtype\tshape\tunit\tbytes\tsha256\n";
// "Use a zero digest for the initial parent" (C2).
inline constexpr const char* kZeroDigest =
    "0000000000000000000000000000000000000000000000000000000000000000";
// Infix of the writer's temporary sibling directory:
//   <target>.amhd-partial.<16 hex>
// A directory whose name contains it is, by definition, not a published
// archive; the reader refuses it (C1: "A consumer must not follow a writer's
// in-progress directory").
inline constexpr const char* kInProgressInfix = ".amhd-partial.";

inline constexpr std::size_t kDigestHexLength = 64;
// Size limits applied BEFORE anything is allocated or parsed.  They bound
// what a damaged or hostile inventory can make the reader allocate.
inline constexpr std::uint64_t kMaxMetadataBytes = 1u << 20;   // root and meta records, 1 MiB
inline constexpr std::uint64_t kMaxIndexBytes = 64u << 20;     // index.tsv, 64 MiB
inline constexpr std::uint64_t kMaxTextBytes = 256u << 20;     // table and config records
inline constexpr std::size_t kMaxValueBytes = 16384;           // one metadata value
inline constexpr std::size_t kMaxKeyBytes = 64;                // one metadata key
inline constexpr std::size_t kMaxIdentifierBytes = 128;        // one identifier token
inline constexpr std::size_t kMaxListEntries = 64;             // tags, capabilities (mask is u64)
inline constexpr std::size_t kMaxRank = 8;                     // array dimensions
inline constexpr std::size_t kMaxPathBytes = 255;              // one inventory path
inline constexpr std::size_t kMaxPathDepth = 8;                // components of a path
inline constexpr std::size_t kMaxUnitBytes = 32;               // one unit string
inline constexpr std::uint64_t kMaxCuts = 9999999999ull;       // ten-digit ordinal directory
inline constexpr std::uint64_t kMaxExtent = 4294967295ull;     // Nr, Ntheta (so N+1 cannot wrap)

// ---------------------------------------------------------------------------
// Errors with context
// ---------------------------------------------------------------------------
// Where a failure was found.  Empty/negative members are omitted.
struct Where {
  std::string file;       // path relative to the archive directory
  std::string record;     // inventory path or metadata key
  std::int64_t cut = -1;  // cut ordinal (directory epochs/NNNNNNNNNN)
};

// Error whose detail reads
//   requested: <requested>; problem: <problem>[; file: F][; record: R][; cut: N]
// (C3: "Every failure carries requested time, ..., missing capability").
Error MakeArchiveError(Code code, const std::string& operation, const std::string& requested,
                       const std::string& problem, const Where& where = Where());

// Add request and location to a bare codec error (same code).
Error WithContext(const Error& bare, const std::string& operation, const std::string& requested,
                  const Where& where = Where());

// ---------------------------------------------------------------------------
// Enumerations of index.tsv
// ---------------------------------------------------------------------------
enum class Kind : std::uint8_t { array = 0, meta = 1, table = 2, config = 3 };
enum class DType : std::uint8_t { f64 = 0, u64 = 1, u32 = 2, u8 = 3, utf8 = 4 };

const char* KindName(Kind kind);
const char* DTypeName(DType dtype);
// Exact, case-sensitive token match; false for anything else.
bool ParseKind(const std::string& token, Kind* out);
bool ParseDType(const std::string& token, DType* out);
// Bytes per element: 8, 8, 4, 1; 0 for utf8 (text has no element size).
std::uint64_t DTypeSize(DType dtype);

// ---------------------------------------------------------------------------
// Scalars and tokens
// ---------------------------------------------------------------------------
// Decimal rendering without padding.  Locale independent.
std::string FormatU64(std::uint64_t value);
// Accepts exactly 0|[1-9][0-9]* within 0 .. 2^64-1.  Rejects a sign, padding
// zeros, blanks, an empty string and overflow.
Result<std::uint64_t> ParseU64(const std::string& text);

// Canonical text of a finite binary64 value: the C-locale "%.17g" rendering
// (17 significant digits always suffice to recover a binary64 bit for bit).
// It is produced by a stream imbued with the classic locale, so it does not
// depend on the process locale.  Negative zero is "-0" (kept bitwise).
// Fails with Code::invalid_input for NaN and infinities.
Result<std::string> FormatF64(double value);
// Accepts ONLY the canonical text of some finite binary64: the text is
// parsed in the classic locale and must reproduce itself through FormatF64.
// So nan, inf, hexadecimal, a leading '+', upper-case 'E', padding, extra
// digits, a shortened or lengthened spelling and any number whose text is
// not the image of a binary64 ("does not round-trip") are all rejected.
Result<double> ParseF64(const std::string& text);

// 64 lowercase hexadecimal characters.
bool IsDigestHex(const std::string& text);
// Metadata key: [A-Za-z_][A-Za-z0-9_]*, at most kMaxKeyBytes.
bool IsKey(const std::string& text);
// Identifier token: one or more of [A-Za-z0-9_.+/:@,-], at most
// kMaxIdentifierBytes (the token alphabet of the configuration parser, so
// every resolved configuration token can be carried verbatim).
bool IsIdentifier(const std::string& text);
// Well-formed UTF-8 (no overlong form, no surrogate, nothing above U+10FFFF).
bool IsValidUtf8(const std::string& bytes);

// ---------------------------------------------------------------------------
// Metadata
// ---------------------------------------------------------------------------
// An ordered, validated key=value map.  Setters refuse what the format cannot
// hold (Code::invalid_input); getters refuse what does not have the requested
// type (Code::corrupt) and name the key.
class Metadata {
 public:
  // Raw text value.  Refuses an invalid key, a duplicate key and a value that
  // is not UTF-8, contains a control character, starts or ends with a space
  // or exceeds kMaxValueBytes.
  Status Set(const std::string& key, const std::string& value);
  Status SetU64(const std::string& key, std::uint64_t value);
  Status SetF64(const std::string& key, double value);  // finite only
  Status SetIdentifier(const std::string& key, const std::string& token);
  Status SetDigest(const std::string& key, const std::string& hex);
  // Vectors: single space between components.  A list may be empty (empty
  // value); numeric vectors must have at least one component.
  Status SetF64List(const std::string& key, const std::vector<double>& values);
  Status SetU64List(const std::string& key, const std::vector<std::uint64_t>& values);
  Status SetIdentifierList(const std::string& key, const std::vector<std::string>& tokens);

  bool Has(const std::string& key) const { return entries_.count(key) != 0; }
  const std::map<std::string, std::string>& entries() const { return entries_; }

  // Non-empty text value.
  Result<std::string> GetText(const std::string& key) const;
  Result<std::string> GetIdentifier(const std::string& key) const;
  Result<std::string> GetDigest(const std::string& key) const;
  Result<std::uint64_t> GetU64(const std::string& key) const;
  Result<double> GetF64(const std::string& key) const;
  // Exactly `count` components.
  Result<std::vector<double>> GetF64List(const std::string& key, std::size_t count) const;
  Result<std::vector<std::uint64_t>> GetU64List(const std::string& key, std::size_t count) const;
  // Zero or more unique identifiers, at most kMaxListEntries.
  Result<std::vector<std::string>> GetIdentifierList(const std::string& key) const;

  // Every key of `keys` must be present and no other key may be (a closed
  // key set: an unknown key is as fatal as a missing one).
  Status RequireExactKeys(const std::vector<std::string>& keys) const;

  // The exact file bytes: `key=value\n` in ascending bytewise key order.
  std::string Format() const;

 private:
  std::map<std::string, std::string> entries_;  // std::string order is bytewise
};

// Strict parser of a metadata file (rules in the header comment).  Errors are
// Code::corrupt and name the 1-based line.
Result<Metadata> ParseMetadata(const std::string& bytes);

// ---------------------------------------------------------------------------
// Text records
// ---------------------------------------------------------------------------
// A `config` record: non-empty well-formed UTF-8, LF line endings, final LF,
// no control character other than LF, at most kMaxTextBytes.
Status ValidateTextRecord(const std::string& bytes);
// A `table` record: as above with TAB as the field separator; the first line
// is the header; every line has the same number of fields as the header and
// no field is empty.  Column meaning is defined by the producer's table
// revision and is not interpreted here.
Status ValidateTable(const std::string& bytes);

// ---------------------------------------------------------------------------
// Inventory
// ---------------------------------------------------------------------------
struct IndexRow {
  std::string path;                  // relative to the archive directory
  Kind kind = Kind::array;
  DType dtype = DType::f64;
  std::vector<std::uint64_t> shape;  // empty <=> `-` (text)
  std::string unit;                  // `-` for text
  std::uint64_t bytes = 0;           // exact file size
  std::string sha256;                // 64 lowercase hex
};
bool operator==(const IndexRow& a, const IndexRow& b);
inline bool operator!=(const IndexRow& a, const IndexRow& b) { return !(a == b); }

// Relative inventory path rules (C1: "Disallow absolute paths, ..., parent
// traversal"): non-empty, at most kMaxPathBytes and kMaxPathDepth
// components, only [A-Za-z0-9._-] and '/', no leading or trailing '/', no
// empty component, no "." or "..", no component starting with '.' or '-'.
Status ValidateRelativePath(const std::string& path);
// Unit strings: 1..kMaxUnitBytes printable ASCII characters without blank.
bool IsUnit(const std::string& text);
// Product of the extents with overflow detection (C1: "Disallow ... integer
// overflow").  Requires rank 1..kMaxRank and every extent >= 1.
Result<std::uint64_t> ElementCount(const std::vector<std::uint64_t>& shape);
// Internal consistency of one row: path rules, kind/dtype/suffix pairing
// (array <-> numeric dtype and `.bin`; meta/config <-> utf8 and `.txt`;
// table <-> utf8 and `.tsv`), shape and unit presence, byte count equal to
// product(shape) * element size without overflow, text size limits, digest.
Status ValidateIndexRow(const IndexRow& row);

// `3,2` or `-`.
std::string FormatShape(const std::vector<std::uint64_t>& shape);
// One row including its terminating LF.
std::string FormatIndexRow(const IndexRow& row);
// Header plus rows.  Refuses invalid rows, rows not in strictly ascending
// path order, a path that is also a directory of another path, and the
// reserved names (index.tsv, SEALED, `root_name`).
Result<std::string> FormatIndex(const std::vector<IndexRow>& rows, const std::string& root_name);
// Strict parser; applies every rule FormatIndex applies and reports duplicate
// records and unsorted rows separately.  Errors name the 1-based line.
Result<std::vector<IndexRow>> ParseIndex(const std::string& bytes, const std::string& root_name);

// SHA-256 over the formatted rows (each with its LF) whose path starts with
// `path_prefix`, in index order.  With prefix `epochs/NNNNNNNNNN/` this is
// the cut digest of C2 ("Compute the cut digest over its sorted index rows
// including terminating LFs"); with prefix `grid/` it is the grid digest.
std::string RowsDigest(const std::vector<IndexRow>& rows, const std::string& path_prefix);

// ---------------------------------------------------------------------------
// Raw arrays: explicit little-endian encoding
// ---------------------------------------------------------------------------
// True when the host stores binary64 as IEEE-754 with the same byte order as
// its 64-bit integers (checked from the bit pattern of 1.0 and of -2.5).
// Encoders/decoders for f64 require it; reader and writer refuse otherwise.
bool HostBinary64Supported();

void EncodeF64(const double* values, std::size_t count, unsigned char* out);        // 8 bytes each
void EncodeU64(const std::uint64_t* values, std::size_t count, unsigned char* out);  // 8 bytes each
void EncodeU32(const std::uint32_t* values, std::size_t count, unsigned char* out);  // 4 bytes each
void DecodeF64(const unsigned char* in, std::size_t count, double* values);
void DecodeU64(const unsigned char* in, std::size_t count, std::uint64_t* values);
void DecodeU32(const unsigned char* in, std::size_t count, std::uint32_t* values);

// Index of the first non-finite element, or -1.
std::int64_t FirstNonFinite(const double* values, std::size_t count);

// ---------------------------------------------------------------------------
// Schema `amhd-series-1`: root metadata (C1, third bullet)
// ---------------------------------------------------------------------------
// Tokens accepted by this implementation.  Anything else is
// Code::unsupported ("Reject unknown required versions").
inline constexpr const char* kUnitsSI = "SI";
inline constexpr const char* kGeometrySpherical = "spherical-axisymmetric";
// Vector records hold physical components along the orthonormal spherical
// unit vectors (r, theta, phi), in that order (C2).
inline constexpr const char* kBasisSpherical = "spherical-orthonormal-1";
inline constexpr const char* kHandednessRight = "right";
// The only conversion to the declared common frame accepted by the first
// reader (C1): x_frame = Q x_solver with a constant rotation Q, a common
// fixed origin, zero relative velocity and zero rotation rate.
inline constexpr const char* kConversionFixedInertial = "fixed-inertial-1";
// Tolerance of Q^T Q = I and det Q = +1 (C1).
inline constexpr double kTriadTolerance = 1e-12;

// Content of series.txt.  Keys are the member names unless noted.
struct SeriesInfo {
  std::string schema = kSeriesSchema;
  std::string units = kUnitsSI;                // declared units
  std::string run_id;                          // run identifier (identifier token)
  std::string index_digest;                    // SHA-256 of index.tsv
  std::string code_revision;                   // identifier token
  std::string code_tree_digest;                // 64 hex
  std::string config_digest;                   // SHA-256 of config.txt
  std::string compiler;                        // compiler and flags identifier (free text)
  std::uint64_t cuts = 0;                      // number of cuts, >= 1
  std::string geometry = kGeometrySpherical;
  std::string basis = kBasisSpherical;
  std::string frame;                           // frame identity (identifier token)
  std::string origin;                          // exact physical origin of the clock (identifier)
  std::string clock;                           // physical clock identity (identifier token)
  std::string conversion = kConversionFixedInertial;
  // Rotation Q in row-major order (Q11 Q12 Q13 Q21 ... Q33).  COLUMN j is
  // solver axis j expressed in the declared common frame (C1).
  std::array<double, 9> triad{{1, 0, 0, 0, 1, 0, 0, 0, 1}};
  std::string handedness = kHandednessRight;
  std::uint64_t nr = 0;                        // key `dimensions` = "Nr Ntheta"
  std::uint64_t ntheta = 0;
  std::vector<std::string> tag_names;          // tag q <-> record tag_mass_<q>
  double gamma = 0.0;                          // adiabatic index, > 1
  double mu0_H_m = 0.0;                        // key `mu0_H_m`, permeability [H/m], > 0
  std::string potential;                       // identifier token
  std::string eos;                             // identifier token
  std::string composition;                     // identifier token
  double coverage_begin_s = 0.0;               // elapsed time of the first cut [s]
  double coverage_end_s = 0.0;                 // elapsed time of the last cut [s]
  std::vector<std::string> capabilities;       // bit i of a cut's capability_mask
};

// The closed key set of series.txt, in ascending bytewise order.
const std::vector<std::string>& SeriesRootKeys();
// Range and token checks of every member (see reader.hpp for the classes).
Status ValidateSeriesInfo(const SeriesInfo& info);
Result<Metadata> FormatSeriesRoot(const SeriesInfo& info);
Result<SeriesInfo> ParseSeriesRoot(const Metadata& root);

// ---------------------------------------------------------------------------
// Schema `amhd-series-1`: one cut (C2, epoch.txt)
// ---------------------------------------------------------------------------
struct CutInfo {
  std::uint64_t ordinal = 0;           // 0-based; directory epochs/NNNNNNNNNN
  double elapsed_s = 0.0;              // key `elapsed_s`: SI seconds since `origin`
  std::string origin;                  // equals SeriesInfo::origin
  std::uint64_t accepted_steps = 0;    // accepted steps since the start of the run
  std::uint64_t generation = 0;        // generation of the accepted state
  std::string predecessor_digest;      // cut digest of ordinal-1; zero digest for ordinal 0
  std::string grid_digest;             // RowsDigest(index, "grid/")
  std::string scope;                   // identifier token defined by the producer
  std::uint64_t capability_mask = 0;   // bit i <-> SeriesInfo::capabilities[i]
  double dt_s = 0.0;                   // final accepted timestep [s], >= 0
  double cfl = 0.0;                    // CFL number of that step, >= 0
  double min_rho_kg_m3 = 0.0;          // minimum density over the cut [kg/m^3], > 0
  double min_p_Pa = 0.0;               // minimum gas pressure over the cut [Pa], > 0
  // Largest relative magnetic flux imbalance measured by the producer: max
  // over cells of |sum of the four signed face fluxes| / (sum of their
  // absolute values); dimensionless, >= 0.
  double max_div_b_residual = 0.0;
  std::uint64_t fallbacks_total = 0;   // solver fallbacks since the start of the run
  std::uint64_t rejections_total = 0;  // rejected steps since the start of the run
};

// The closed key set of epoch.txt, in ascending bytewise order.
const std::vector<std::string>& CutKeys();
// Ranges of one cut; `capability_count` is SeriesInfo::capabilities.size().
Status ValidateCutInfo(const CutInfo& cut, std::size_t capability_count);
Result<Metadata> FormatCutMetadata(const CutInfo& cut, std::size_t capability_count);
Result<CutInfo> ParseCutMetadata(const Metadata& metadata, std::size_t capability_count);

// Lineage of the first cut: ordinal 0 and a zero predecessor digest.
Status ValidateFirstCut(const CutInfo& first);
// Lineage of `next` after `previous` whose cut digest is `previous_digest`
// (C2 and E4 "replay stale generation", "Write diagnostics from a rejected
// state"): ordinal = previous + 1; predecessor digest equal; elapsed time,
// accepted step count and generation strictly increasing; cumulative
// fallback and rejection counts not decreasing; same grid digest and origin.
// Every violation is Code::generation_conflict.
Status ValidateCutSuccession(const CutInfo& previous, const std::string& previous_digest,
                             const CutInfo& next);

// `epochs/NNNNNNNNNN` (ten digits, zero padded) for ordinal <= kMaxCuts - 1.
std::string CutDirectory(std::uint64_t ordinal);
// Path of record `name` (file name such as "mass.bin") of a cut.
std::string CutRecordPath(std::uint64_t ordinal, const std::string& file_name);

// ---------------------------------------------------------------------------
// Schema `amhd-series-1`: normative records (C2 table, A2 shapes and units)
// ---------------------------------------------------------------------------
struct RecordRule {
  std::string file_name;             // e.g. "mass.bin", "epoch.txt"
  Kind kind = Kind::array;
  DType dtype = DType::f64;
  std::vector<std::uint64_t> shape;  // empty for text
  std::string unit;                  // `-` for text
  bool required = true;
};
// The two grid records, paths relative to the archive directory:
//   grid/r_face_m.bin       f64  (Nr+1)      m    strictly increasing, > 0
//   grid/theta_face_rad.bin f64  (Ntheta+1)  rad  strictly increasing in [0, pi]
std::vector<RecordRule> GridRecordRules(const SeriesInfo& info);
// Records of one cut, file names relative to its directory.  With cell shape
// (Nr, Ntheta), angular index fastest (A2: k = i*Ntheta + j):
//   required  epoch.txt (meta)
//             mass kg, pr kg.m/s, ptheta kg.m/s, lz kg.m2/s, etot J   cell
//             flux_r Wb (Nr+1, Ntheta); flux_theta Wb (Nr, Ntheta+1);
//             flux_phi Wb cell; tag_mass_<q> kg cell for every tag q
//             region u8, valid u8, flags u32  cell, unit 1
//             ledger.tsv (table)
//   optional  rho kg/m3, p Pa, div_v 1/s, heat W/m3, div_B T/m   cell
//             v m/s, B T   (Nr, Ntheta, 3)
std::vector<RecordRule> CutRecordRules(const SeriesInfo& info);

// Rows of one cut inside the inventory.
struct CutRows {
  std::size_t first = 0;      // first row of the cut
  std::size_t count = 0;      // number of rows
  std::size_t epoch_row = 0;  // row of epoch.txt
};
struct SeriesLayout {
  std::size_t config_row = 0;
  std::size_t r_face_row = 0;
  std::size_t theta_face_row = 0;
  std::vector<CutRows> cuts;           // index = ordinal
  std::vector<std::size_t> track_rows;  // tracks/surfaces.tsv, tracks/limits.tsv if present
};
// Check a parsed inventory against the closed record set of amhd-series-1:
// config.txt, the two grid records, for every ordinal 0 .. cuts-1 the cut
// records with exactly the normative kind, dtype, shape and unit, every
// required record present, optionally tracks/surfaces.tsv and
// tracks/limits.tsv, and nothing else.
Result<SeriesLayout> ValidateSeriesInventory(const std::vector<IndexRow>& rows,
                                             const SeriesInfo& info);

// Content rules applied by the writer before writing and by the reader after
// the hash check and before data is handed out:
//   * every f64 element finite (Code::nonphysical);
//   * region codes 0..5, validity 0 or 1 (Code::corrupt) -- C2.
// `file_name` is the record's file name ("region.bin", ...).
Status ValidateSeriesArrayContent(const std::string& file_name, DType dtype, const void* values,
                                  std::uint64_t count);
// Face coordinates (C2, A2): finite; radii strictly increasing and positive;
// colatitudes strictly increasing within [0, pi] where pi is the binary64
// nearest to the mathematical constant.  Code::nonphysical otherwise.
Status ValidateGridCoordinates(const std::vector<double>& r_face_m,
                               const std::vector<double>& theta_face_rad);
// The binary64 nearest to pi: the largest admissible colatitude.
inline constexpr double kPi = 3.14159265358979323846264338327950288;

}  // namespace AMPS::MHD::Archive
