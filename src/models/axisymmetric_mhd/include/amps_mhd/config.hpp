// amps_mhd/config.hpp
//
// Strict, generic key=value configuration parser (proposal draft 3.1,
// Appendix B1 "Configuration rules").  The parser knows NO MHD key: every
// allowed key, its type, range, unit suffix and default is declared by the
// caller in a ConfigSchema.  The schema is built once at start-up; building
// it with an inconsistent entry is a programming error reported as
// Code::invalid_input by the Add* call.
//
// Input grammar (all rules are enforced; every violation is an error)
//   * The input is a byte string that must be well-formed UTF-8 (Unicode
//     Table 3-7: no overlong forms, no surrogates, nothing above U+10FFFF,
//     no truncated sequences).  A UTF-8 byte-order mark and NUL bytes are
//     rejected anywhere.  Non-ASCII text is allowed only in comment lines:
//     keys and values are ASCII, so the canonical text below never depends
//     on Unicode normalization.
//   * Lines end at LF (0x0A).  A final line without LF is accepted.  Each
//     line is stripped of leading and trailing ASCII whitespace
//     (SP, HT, LF, VT, FF, CR), so CRLF files are accepted.
//   * After stripping, an empty line is ignored and a line whose first byte
//     is '#' is a whole-line comment.  There are NO inline comments.
//   * Every other line is exactly one assignment `key=value`: the line is
//     split at its first '=', key and value are stripped of ASCII
//     whitespace; the key must be non-empty and match [a-z][A-Za-z0-9_]*
//     (upper case is admissible only inside a declared unit suffix, see
//     below); the value must be non-empty and must not contain ASCII
//     whitespace (an extra token) or a second '='.
//   * Keys are case-sensitive.  A key absent from the schema is rejected (with
//     a "unit mismatch" hint when it shares a stem with a dimensional schema
//     key), a key assigned twice is rejected, a required key that is never
//     assigned is rejected.
//
// Value grammars (C locale, independent of the process locale)
//   real        -?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]+)?
//               i.e. the JSON number grammar: no leading '+', no leading
//               zeros, digits required on both sides of '.', no nan/inf,
//               no hexadecimal, no ',' decimal separator.  The decimal value
//               is rounded to nearest binary64 (correctly rounded strtod in
//               the classic "C" locale).  Rejected: overflow to infinity, a
//               nonzero literal that rounds to zero, and a nonzero literal
//               whose magnitude falls in the subnormal range (< DBL_MIN,
//               2.2250738585072014e-308), because it would silently carry
//               fewer than 53 significant bits.  -0 is stored as +0.
//   count       0|[1-9][0-9]*  (no sign, no fraction, no exponent, no
//               leading zeros), 0 .. 2^64-1.
//   integer     -?(0|[1-9][0-9]*), -2^63 .. 2^63-1.
//   boolean     exactly `true` or `false`.
//   enumeration one of the declared tokens (case-sensitive).
//   string      a token: one or more of [A-Za-z0-9_.+/:@,-].
//
// Units-in-name rule
//   Every dimensional key carries its SI unit as a name suffix.  Real, count
//   and integer entries declare `unit_suffix` ("" = dimensionless).  A
//   non-empty suffix must match (_[A-Za-z0-9]+)+ (e.g. _m, _s, _m_s, _kg_m3,
//   _T, _Pa, _rad, _m3_s2), the key must END with it, and the remaining stem
//   must match [a-z][a-z0-9_]* without a trailing '_'.  A dimensionless key
//   must match [a-z][a-z0-9_]*.  A schema entry violating this is refused at
//   construction, so a unit mismatch cannot be introduced through the
//   schema.  Limitation: a suffix cannot prove that the stem itself carries
//   no second unit (e.g. `x_m_s` declared with unit `_s`); review the schema.
//
// Output
//   ParsedConfig holds typed values (wrong-type access is an error), the
//   original input bytes verbatim, and the canonical resolved text: every
//   schema key (explicit or defaulted) in ascending byte order, one
//   `key=value` LF-terminated line each, reals printed as C-locale "%.17g"
//   (round-trips binary64 exactly), counts/integers in decimal, booleans as
//   true/false, tokens verbatim.  Its SHA-256 (lowercase hex) identifies the
//   resolved configuration independently of comments, ordering, whitespace
//   and equivalent numeric spellings.  The SHA-256 of the raw input bytes is
//   provided as well.
//
// Failure behaviour
//   Every error is an AMPS::MHD::Error with Code::invalid_input.  Parse
//   errors name the 1-based line ("line 7, key 'gamma': ...", or
//   "line 3: ..." when no key can be identified); a missing required key is
//   reported as "key 'nr' (no line): ...".  The parser stops at the first
//   error in line order (all lines are checked before missing keys).  No
//   value is ever defaulted, clamped, rounded to a range or repaired.
//   Nothing throws except std::bad_alloc.
#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

enum class ConfigType : std::uint8_t {
  real = 0,
  count = 1,
  integer = 2,
  enumeration = 3,
  boolean = 4,
  string = 5
};

const char* ConfigTypeName(ConfigType t);

// Admissible interval of a real value.  Bounds may be +-infinity (open
// ends); NaN bounds are refused.  An empty interval is refused.
struct RealRange {
  double min = -std::numeric_limits<double>::infinity();
  bool min_inclusive = true;
  double max = std::numeric_limits<double>::infinity();
  bool max_inclusive = true;

  static RealRange Any() { return RealRange{}; }
  static RealRange Positive() { return {0.0, false, std::numeric_limits<double>::infinity(), true}; }
  static RealRange NonNegative() { return {0.0, true, std::numeric_limits<double>::infinity(), true}; }
  static RealRange Closed(double lo, double hi) { return {lo, true, hi, true}; }
  static RealRange Make(double lo, bool lo_inclusive, double hi, bool hi_inclusive) {
    return {lo, lo_inclusive, hi, hi_inclusive};
  }
};

// Inclusive bounds of a count (non-negative integer).
struct CountRange {
  std::uint64_t min = 0;
  std::uint64_t max = std::numeric_limits<std::uint64_t>::max();
};

// Inclusive bounds of a signed integer.
struct IntegerRange {
  std::int64_t min = std::numeric_limits<std::int64_t>::min();
  std::int64_t max = std::numeric_limits<std::int64_t>::max();
};

// One typed value.  Only the member selected by `type` is meaningful;
// enumeration and string values live in `token`.
struct ConfigValue {
  ConfigType type = ConfigType::string;
  double real = 0.0;
  std::uint64_t count = 0;
  std::int64_t integer = 0;
  bool boolean = false;
  std::string token;
};

// Declaration of one allowed key (read-only view for callers).
struct KeySpec {
  std::string key;
  ConfigType type = ConfigType::string;
  std::string unit_suffix;            // "" = dimensionless or non-numeric
  RealRange real_range;               // type == real
  CountRange count_range;             // type == count
  IntegerRange integer_range;         // type == integer
  std::vector<std::string> allowed;   // type == enumeration, declaration order
  bool required = true;
  ConfigValue default_value;          // meaningful iff !required
};

class ConfigSchema {
 public:
  // Each Add* declares one key.  `default_value` empty (std::nullopt) makes
  // the key REQUIRED; otherwise the key is optional and the default is
  // validated exactly like an input value (range, token grammar, allowed
  // set).  On any inconsistency (invalid name, unit-suffix mismatch, invalid
  // range, invalid default, duplicate key, empty/duplicate enumeration
  // tokens) the call returns Code::invalid_input and leaves the schema
  // unchanged.
  Status AddReal(const std::string& key, const std::string& unit_suffix, const RealRange& range,
                 std::optional<double> default_value = std::nullopt);
  Status AddCount(const std::string& key, const std::string& unit_suffix, const CountRange& range,
                  std::optional<std::uint64_t> default_value = std::nullopt);
  Status AddInteger(const std::string& key, const std::string& unit_suffix,
                    const IntegerRange& range,
                    std::optional<std::int64_t> default_value = std::nullopt);
  Status AddEnumeration(const std::string& key, const std::vector<std::string>& allowed,
                        std::optional<std::string> default_value = std::nullopt);
  Status AddBoolean(const std::string& key, std::optional<bool> default_value = std::nullopt);
  Status AddString(const std::string& key, std::optional<std::string> default_value = std::nullopt);

  // nullptr if `key` is not declared.
  const KeySpec* Find(const std::string& key) const;
  // All declarations, keyed and ordered by name (ascending byte order).
  const std::map<std::string, KeySpec>& specs() const { return specs_; }

 private:
  Status Insert(KeySpec spec, const char* operation);
  std::map<std::string, KeySpec> specs_;
};

class ParsedConfig;
Result<ParsedConfig> ParseConfig(const std::string& input_bytes, const ConfigSchema& schema);

class ParsedConfig {
 public:
  // Typed accessors.  An undeclared key or a type different from the
  // declaration returns Code::invalid_input; never a default value.
  Result<double> GetReal(const std::string& key) const;
  Result<std::uint64_t> GetCount(const std::string& key) const;
  Result<std::int64_t> GetInteger(const std::string& key) const;
  Result<std::string> GetEnumeration(const std::string& key) const;
  Result<bool> GetBoolean(const std::string& key) const;
  Result<std::string> GetString(const std::string& key) const;

  // 1-based input line that assigned `key`, or 0 if the schema default was
  // used.  Undeclared key -> Code::invalid_input.
  Result<std::size_t> SourceLine(const std::string& key) const;

  // Exact input bytes, unmodified.
  const std::string& input_bytes() const { return input_bytes_; }
  // Lowercase hex SHA-256 of input_bytes().
  const std::string& input_sha256() const { return input_sha256_; }
  // Canonical resolved representation (see file comment).
  const std::string& canonical_text() const { return canonical_text_; }
  // Lowercase hex SHA-256 of canonical_text().
  const std::string& canonical_sha256() const { return canonical_sha256_; }

 private:
  friend Result<ParsedConfig> ParseConfig(const std::string& input_bytes,
                                          const ConfigSchema& schema);
  struct Stored {
    ConfigValue value;
    std::size_t line = 0;  // 0 = schema default
  };
  ParsedConfig() = default;
  Result<const Stored*> Lookup(const std::string& key, ConfigType want,
                               const char* operation) const;

  std::map<std::string, Stored> values_;
  std::string input_bytes_, input_sha256_, canonical_text_, canonical_sha256_;
};

}  // namespace AMPS::MHD
