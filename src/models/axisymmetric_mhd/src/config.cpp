// config.cpp -- strict key=value configuration parser (see amps_mhd/config.hpp).
//
// Implementation notes
//   * Every lexical decision is made by explicit byte tests in this file; no
//     <cctype> function is used because those depend on the process locale.
//   * Real numbers are first validated against the JSON number grammar by a
//     hand-written scanner, then converted by an std::istringstream imbued
//     with std::locale::classic().  libstdc++ implements that conversion with
//     strtod_l in the "C" locale (correctly rounded by glibc), so the result
//     does not depend on setlocale()/std::locale::global() of the host
//     program.  Overflow is reported by the stream (failbit); underflow and
//     subnormal results are detected here from the literal's digits.
//   * Canonical reals are printed by an std::ostringstream imbued with the
//     classic locale at precision 17 in the default float field, which is
//     exactly C "%.17g": 17 significant digits round-trip every binary64.
#include "amps_mhd/config.hpp"

#include <cfloat>
#include <cmath>
#include <iomanip>
#include <locale>
#include <sstream>
#include <utility>

#include "amps_mhd/sha256.hpp"

namespace AMPS::MHD {

const char* ConfigTypeName(ConfigType t) {
  switch (t) {
    case ConfigType::real: return "real";
    case ConfigType::count: return "count";
    case ConfigType::integer: return "integer";
    case ConfigType::enumeration: return "enumeration";
    case ConfigType::boolean: return "boolean";
    case ConfigType::string: return "string";
  }
  return "unknown";
}

namespace {

constexpr const char* kParseOp = "ParseConfig";

// ---------------------------------------------------------------------------
// Byte classes (ASCII only, locale independent).
// ---------------------------------------------------------------------------
bool IsAsciiSpace(char c) {
  return c == ' ' || c == '\t' || c == '\n' || c == '\v' || c == '\f' || c == '\r';
}
bool IsLower(char c) { return c >= 'a' && c <= 'z'; }
bool IsUpper(char c) { return c >= 'A' && c <= 'Z'; }
bool IsDigit(char c) { return c >= '0' && c <= '9'; }
bool IsTokenChar(char c) {
  return IsLower(c) || IsUpper(c) || IsDigit(c) || c == '_' || c == '.' || c == '+' || c == '/' ||
         c == ':' || c == '@' || c == ',' || c == '-';
}

std::string Trim(const std::string& s) {
  std::size_t b = 0, e = s.size();
  while (b < e && IsAsciiSpace(s[b])) ++b;
  while (e > b && IsAsciiSpace(s[e - 1])) --e;
  return s.substr(b, e - b);
}

// Printable rendering of arbitrary bytes for error details: printable ASCII
// verbatim, everything else as \xNN; long strings are truncated.
std::string Quote(const std::string& s) {
  static const char kHex[] = "0123456789ABCDEF";
  constexpr std::size_t kMaxShown = 64;  // keeps error details one line long
  std::string out = "'";
  for (std::size_t i = 0; i < s.size() && i < kMaxShown; ++i) {
    const unsigned char c = static_cast<unsigned char>(s[i]);
    if (c >= 0x20 && c < 0x7f && c != '\\' && c != '\'') {
      out.push_back(static_cast<char>(c));
    } else {
      out += "\\x";
      out.push_back(kHex[c >> 4]);
      out.push_back(kHex[c & 0x0f]);
    }
  }
  if (s.size() > kMaxShown) out += "...";
  out += "'";
  return out;
}

// Lower-case name grammar [a-z][a-z0-9_]* (schema stems, dimensionless keys).
bool IsLowerName(const std::string& s) {
  if (s.empty() || !IsLower(s[0])) return false;
  for (char c : s)
    if (!(IsLower(c) || IsDigit(c) || c == '_')) return false;
  return true;
}

// Lexical key grammar of an input line: [a-z][A-Za-z0-9_]*.  Upper case can
// only match a schema key through a declared unit suffix (e.g. _T, _Pa).
bool IsInputKey(const std::string& s) {
  if (s.empty() || !IsLower(s[0])) return false;
  for (char c : s)
    if (!(IsLower(c) || IsUpper(c) || IsDigit(c) || c == '_')) return false;
  return true;
}

// Unit suffix grammar (_[A-Za-z0-9]+)+.
bool IsUnitSuffix(const std::string& s) {
  if (s.size() < 2 || s[0] != '_') return false;
  bool segment_has_char = false;
  for (std::size_t i = 1; i < s.size(); ++i) {
    const char c = s[i];
    if (c == '_') {
      if (!segment_has_char) return false;
      segment_has_char = false;
    } else if (IsLower(c) || IsUpper(c) || IsDigit(c)) {
      segment_has_char = true;
    } else {
      return false;
    }
  }
  return segment_has_char;
}

bool IsToken(const std::string& s) {
  if (s.empty()) return false;
  for (char c : s)
    if (!IsTokenChar(c)) return false;
  return true;
}

// Index of the first byte of the first ill-formed UTF-8 sequence in s, or
// npos.  Well-formed sequences per Unicode 15, Table 3-7.
std::size_t FindInvalidUtf8(const std::string& s) {
  const std::size_t n = s.size();
  std::size_t i = 0;
  auto in = [&](std::size_t k, unsigned lo, unsigned hi) {
    if (k >= n) return false;
    const unsigned c = static_cast<unsigned char>(s[k]);
    return c >= lo && c <= hi;
  };
  while (i < n) {
    const unsigned c = static_cast<unsigned char>(s[i]);
    if (c <= 0x7f) {
      i += 1;
    } else if (c >= 0xc2 && c <= 0xdf) {
      if (!in(i + 1, 0x80, 0xbf)) return i;
      i += 2;
    } else if (c == 0xe0) {
      if (!in(i + 1, 0xa0, 0xbf) || !in(i + 2, 0x80, 0xbf)) return i;
      i += 3;
    } else if ((c >= 0xe1 && c <= 0xec) || c == 0xee || c == 0xef) {
      if (!in(i + 1, 0x80, 0xbf) || !in(i + 2, 0x80, 0xbf)) return i;
      i += 3;
    } else if (c == 0xed) {  // excludes UTF-16 surrogates U+D800..U+DFFF
      if (!in(i + 1, 0x80, 0x9f) || !in(i + 2, 0x80, 0xbf)) return i;
      i += 3;
    } else if (c == 0xf0) {
      if (!in(i + 1, 0x90, 0xbf) || !in(i + 2, 0x80, 0xbf) || !in(i + 3, 0x80, 0xbf)) return i;
      i += 4;
    } else if (c >= 0xf1 && c <= 0xf3) {
      if (!in(i + 1, 0x80, 0xbf) || !in(i + 2, 0x80, 0xbf) || !in(i + 3, 0x80, 0xbf)) return i;
      i += 4;
    } else if (c == 0xf4) {  // excludes code points above U+10FFFF
      if (!in(i + 1, 0x80, 0x8f) || !in(i + 2, 0x80, 0xbf) || !in(i + 3, 0x80, 0xbf)) return i;
      i += 4;
    } else {
      return i;  // 0x80..0xC1 (continuation/overlong lead) and 0xF5..0xFF
    }
  }
  return std::string::npos;
}

// ---------------------------------------------------------------------------
// Value scanners.  Each returns true on success; on failure `why` receives a
// short reason (no line/key; the caller adds them).
// ---------------------------------------------------------------------------
bool ParseReal(const std::string& v, double* out, std::string* why) {
  // Grammar check (JSON number) and detection of a nonzero mantissa digit.
  std::size_t i = 0;
  const std::size_t n = v.size();
  bool nonzero = false;
  if (i < n && v[i] == '-') ++i;
  if (i >= n || !IsDigit(v[i])) {
    *why = "not a decimal real: expected a digit (grammar -?(0|[1-9][0-9]*)(.[0-9]+)?([eE][+-]?[0-9]+)?; "
           "no '+', nan, inf, hexadecimal or ',' separator)";
    return false;
  }
  if (v[i] == '0') {
    ++i;
    if (i < n && IsDigit(v[i])) {
      *why = "not a decimal real: leading zero";
      return false;
    }
  } else {
    for (; i < n && IsDigit(v[i]); ++i)
      if (v[i] != '0') nonzero = true;
  }
  if (i < n && v[i] == '.') {
    ++i;
    if (i >= n || !IsDigit(v[i])) {
      *why = "not a decimal real: '.' must be followed by a digit";
      return false;
    }
    for (; i < n && IsDigit(v[i]); ++i)
      if (v[i] != '0') nonzero = true;
  }
  if (i < n && (v[i] == 'e' || v[i] == 'E')) {
    ++i;
    if (i < n && (v[i] == '+' || v[i] == '-')) ++i;
    if (i >= n || !IsDigit(v[i])) {
      *why = "not a decimal real: exponent without digits";
      return false;
    }
    while (i < n && IsDigit(v[i])) ++i;
  }
  if (i != n) {
    *why = "not a decimal real: trailing characters";
    return false;
  }
  // Conversion in the classic locale.
  std::istringstream in(v);
  in.imbue(std::locale::classic());
  double x = 0.0;
  in >> x;
  if (in.fail()) {
    // The grammar is already valid, so the only failure mode is overflow
    // (libstdc++ sets failbit and stores +-DBL_MAX).
    *why = "real literal overflows binary64";
    return false;
  }
  if (in.peek() != std::char_traits<char>::eof()) {
    *why = "real literal not fully consumed by the C-locale conversion";
    return false;
  }
  if (!std::isfinite(x)) {
    *why = "real literal is not finite";
    return false;
  }
  if (nonzero && x == 0.0) {
    *why = "nonzero real literal underflows to zero in binary64";
    return false;
  }
  if (nonzero && std::fabs(x) < DBL_MIN) {
    *why = "nonzero real literal lies in the subnormal range (|x| < 2.2250738585072014e-308)";
    return false;
  }
  if (x == 0.0) x = 0.0;  // -0 -> +0: one canonical spelling of zero
  *out = x;
  return true;
}

// Unsigned decimal 0|[1-9][0-9]* into *out (no overflow).
bool ParseUnsignedDigits(const std::string& v, std::size_t begin, std::uint64_t limit,
                         std::uint64_t* out, std::string* why) {
  const std::size_t n = v.size();
  if (begin >= n || !IsDigit(v[begin])) {
    *why = "expected a decimal digit";
    return false;
  }
  if (v[begin] == '0' && begin + 1 < n) {
    *why = IsDigit(v[begin + 1]) ? "leading zero" : "trailing characters (fraction or exponent?)";
    return false;
  }
  std::uint64_t acc = 0;
  for (std::size_t i = begin; i < n; ++i) {
    if (!IsDigit(v[i])) {
      *why = "trailing characters (fraction, exponent or garbage)";
      return false;
    }
    const std::uint64_t d = static_cast<std::uint64_t>(v[i] - '0');
    if (acc > (limit - d) / 10u) {
      *why = "integer literal overflows its range";
      return false;
    }
    acc = acc * 10u + d;
  }
  *out = acc;
  return true;
}

bool ParseCount(const std::string& v, std::uint64_t* out, std::string* why) {
  if (!v.empty() && (v[0] == '+' || v[0] == '-')) {
    *why = "a count is an unsigned decimal integer (no sign)";
    return false;
  }
  if (!ParseUnsignedDigits(v, 0, std::numeric_limits<std::uint64_t>::max(), out, why)) {
    *why = "not a count (grammar 0|[1-9][0-9]*): " + *why;
    return false;
  }
  return true;
}

bool ParseInteger(const std::string& v, std::int64_t* out, std::string* why) {
  const bool negative = !v.empty() && v[0] == '-';
  // |INT64_MIN| = 2^63 = INT64_MAX + 1.
  const std::uint64_t limit =
      static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max()) + (negative ? 1u : 0u);
  std::uint64_t magnitude = 0;
  if (!v.empty() && v[0] == '+') {
    *why = "not an integer: leading '+' is not allowed";
    return false;
  }
  if (!ParseUnsignedDigits(v, negative ? 1 : 0, limit, &magnitude, why)) {
    *why = "not an integer (grammar -?(0|[1-9][0-9]*)): " + *why;
    return false;
  }
  if (negative) {
    // Two's-complement-safe negation: -(m-1) - 1 for m >= 1.
    *out = (magnitude == 0) ? 0 : -static_cast<std::int64_t>(magnitude - 1u) - 1;
  } else {
    *out = static_cast<std::int64_t>(magnitude);
  }
  return true;
}

std::string FormatReal(double x) {
  std::ostringstream os;
  os.imbue(std::locale::classic());
  os << std::setprecision(17) << x;  // == C "%.17g"
  return os.str();
}

std::string FormatValue(const ConfigValue& v) {
  switch (v.type) {
    case ConfigType::real: return FormatReal(v.real);
    case ConfigType::count: return std::to_string(v.count);
    case ConfigType::integer: return std::to_string(v.integer);
    case ConfigType::boolean: return v.boolean ? "true" : "false";
    case ConfigType::enumeration:
    case ConfigType::string: return v.token;
  }
  return "";
}

std::string DescribeRange(const RealRange& r) {
  return std::string(r.min_inclusive ? "[" : "(") + FormatReal(r.min) + ", " + FormatReal(r.max) +
         (r.max_inclusive ? "]" : ")");
}

bool InRange(double x, const RealRange& r) {
  const bool lo = r.min_inclusive ? (x >= r.min) : (x > r.min);
  const bool hi = r.max_inclusive ? (x <= r.max) : (x < r.max);
  return lo && hi;
}

// Semantic check of an already typed value against its declaration (range,
// allowed set, token grammar).  Shared by input values (after ConvertText's
// lexical scan) and by schema defaults (at Add* time), so a default can never
// be something the parser would reject.
bool CheckValue(const KeySpec& spec, const ConfigValue& v, std::string* why) {
  switch (spec.type) {
    case ConfigType::real:
      if (!std::isfinite(v.real)) {
        *why = "real value is not finite";
        return false;
      }
      if (v.real != 0.0 && std::fabs(v.real) < DBL_MIN) {
        *why = "real value lies in the subnormal range";
        return false;
      }
      if (!InRange(v.real, spec.real_range)) {
        *why = "value " + FormatReal(v.real) + " outside the admissible interval " +
               DescribeRange(spec.real_range);
        return false;
      }
      return true;
    case ConfigType::count:
      if (v.count < spec.count_range.min || v.count > spec.count_range.max) {
        *why = "count " + std::to_string(v.count) + " outside [" +
               std::to_string(spec.count_range.min) + ", " + std::to_string(spec.count_range.max) +
               "]";
        return false;
      }
      return true;
    case ConfigType::integer:
      if (v.integer < spec.integer_range.min || v.integer > spec.integer_range.max) {
        *why = "integer " + std::to_string(v.integer) + " outside [" +
               std::to_string(spec.integer_range.min) + ", " +
               std::to_string(spec.integer_range.max) + "]";
        return false;
      }
      return true;
    case ConfigType::enumeration:
      for (const std::string& a : spec.allowed)
        if (a == v.token) return true;
      {
        std::string list;
        for (const std::string& a : spec.allowed) list += (list.empty() ? "" : "|") + a;
        *why = "value " + Quote(v.token) + " is not one of {" + list + "} (case-sensitive)";
      }
      return false;
    case ConfigType::boolean: return true;
    case ConfigType::string:
      if (!IsToken(v.token)) {
        *why = "value " + Quote(v.token) + " is not a token [A-Za-z0-9_.+/:@,-]+";
        return false;
      }
      return true;
  }
  *why = "unknown type";
  return false;
}

bool ConvertText(const KeySpec& spec, const std::string& text, ConfigValue* out,
                 std::string* why) {
  ConfigValue v;
  v.type = spec.type;
  switch (spec.type) {
    case ConfigType::real:
      if (!ParseReal(text, &v.real, why)) return false;
      break;
    case ConfigType::count:
      if (!ParseCount(text, &v.count, why)) return false;
      break;
    case ConfigType::integer:
      if (!ParseInteger(text, &v.integer, why)) return false;
      break;
    case ConfigType::boolean:
      if (text == "true") {
        v.boolean = true;
      } else if (text == "false") {
        v.boolean = false;
      } else {
        *why = "not a boolean: only 'true' or 'false' are accepted";
        return false;
      }
      break;
    case ConfigType::enumeration:
    case ConfigType::string:
      v.token = text;
      break;
  }
  if (!CheckValue(spec, v, why)) return false;
  *out = std::move(v);
  return true;
}

Error LineError(std::size_t line, const std::string& key, const std::string& what) {
  std::string d = "line " + std::to_string(line);
  if (!key.empty()) d += ", key " + Quote(key);
  d += ": " + what;
  return MakeError(Code::invalid_input, kParseOp, d);
}

// Validate the key name against its declared unit suffix (see header).
bool CheckKeyAndUnit(const std::string& key, const std::string& unit, std::string* why) {
  if (unit.empty()) {
    if (!IsLowerName(key)) {
      *why = "key name must match [a-z][a-z0-9_]* (dimensionless) ";
      return false;
    }
    return true;
  }
  if (!IsUnitSuffix(unit)) {
    *why = "unit suffix " + Quote(unit) + " must match (_[A-Za-z0-9]+)+";
    return false;
  }
  if (key.size() <= unit.size() || key.compare(key.size() - unit.size(), unit.size(), unit) != 0) {
    *why = "unit mismatch: key does not end with its declared unit suffix " + Quote(unit);
    return false;
  }
  const std::string stem = key.substr(0, key.size() - unit.size());
  if (!IsLowerName(stem) || stem.back() == '_') {
    *why = "key stem " + Quote(stem) + " must match [a-z][a-z0-9_]* without a trailing '_'";
    return false;
  }
  return true;
}

Status SchemaError(const char* operation, const std::string& key, const std::string& what) {
  return MakeError(Code::invalid_input, operation, "key " + Quote(key) + ": " + what);
}

}  // namespace

// ---------------------------------------------------------------------------
// ConfigSchema
// ---------------------------------------------------------------------------
Status ConfigSchema::Insert(KeySpec spec, const char* operation) {
  std::string why;
  if (!CheckKeyAndUnit(spec.key, spec.unit_suffix, &why))
    return SchemaError(operation, spec.key, why);
  if (specs_.count(spec.key)) return SchemaError(operation, spec.key, "declared twice");
  if (!spec.required && !CheckValue(spec, spec.default_value, &why))
    return SchemaError(operation, spec.key, "invalid default: " + why);
  const std::string key = spec.key;
  specs_.emplace(key, std::move(spec));
  return Status::Ok();
}

Status ConfigSchema::AddReal(const std::string& key, const std::string& unit_suffix,
                             const RealRange& range, std::optional<double> default_value) {
  const char* op = "ConfigSchema::AddReal";
  if (std::isnan(range.min) || std::isnan(range.max))
    return SchemaError(op, key, "range bound is NaN");
  if (!(range.min < range.max || (range.min == range.max && range.min_inclusive &&
                                  range.max_inclusive && std::isfinite(range.min))))
    return SchemaError(op, key, "empty admissible interval " + DescribeRange(range));
  KeySpec s;
  s.key = key;
  s.type = ConfigType::real;
  s.unit_suffix = unit_suffix;
  s.real_range = range;
  s.required = !default_value.has_value();
  s.default_value.type = ConfigType::real;
  if (default_value) s.default_value.real = (*default_value == 0.0) ? 0.0 : *default_value;
  return Insert(std::move(s), op);
}

Status ConfigSchema::AddCount(const std::string& key, const std::string& unit_suffix,
                              const CountRange& range, std::optional<std::uint64_t> default_value) {
  const char* op = "ConfigSchema::AddCount";
  if (range.min > range.max) return SchemaError(op, key, "count range min exceeds max");
  KeySpec s;
  s.key = key;
  s.type = ConfigType::count;
  s.unit_suffix = unit_suffix;
  s.count_range = range;
  s.required = !default_value.has_value();
  s.default_value.type = ConfigType::count;
  if (default_value) s.default_value.count = *default_value;
  return Insert(std::move(s), op);
}

Status ConfigSchema::AddInteger(const std::string& key, const std::string& unit_suffix,
                                const IntegerRange& range,
                                std::optional<std::int64_t> default_value) {
  const char* op = "ConfigSchema::AddInteger";
  if (range.min > range.max) return SchemaError(op, key, "integer range min exceeds max");
  KeySpec s;
  s.key = key;
  s.type = ConfigType::integer;
  s.unit_suffix = unit_suffix;
  s.integer_range = range;
  s.required = !default_value.has_value();
  s.default_value.type = ConfigType::integer;
  if (default_value) s.default_value.integer = *default_value;
  return Insert(std::move(s), op);
}

Status ConfigSchema::AddEnumeration(const std::string& key, const std::vector<std::string>& allowed,
                                    std::optional<std::string> default_value) {
  const char* op = "ConfigSchema::AddEnumeration";
  if (allowed.empty()) return SchemaError(op, key, "enumeration without allowed tokens");
  for (std::size_t i = 0; i < allowed.size(); ++i) {
    if (!IsToken(allowed[i]))
      return SchemaError(op, key, "allowed value " + Quote(allowed[i]) + " is not a token");
    for (std::size_t j = 0; j < i; ++j)
      if (allowed[j] == allowed[i])
        return SchemaError(op, key, "allowed value " + Quote(allowed[i]) + " listed twice");
  }
  KeySpec s;
  s.key = key;
  s.type = ConfigType::enumeration;
  s.allowed = allowed;
  s.required = !default_value.has_value();
  s.default_value.type = ConfigType::enumeration;
  if (default_value) s.default_value.token = *default_value;
  return Insert(std::move(s), op);
}

Status ConfigSchema::AddBoolean(const std::string& key, std::optional<bool> default_value) {
  KeySpec s;
  s.key = key;
  s.type = ConfigType::boolean;
  s.required = !default_value.has_value();
  s.default_value.type = ConfigType::boolean;
  if (default_value) s.default_value.boolean = *default_value;
  return Insert(std::move(s), "ConfigSchema::AddBoolean");
}

Status ConfigSchema::AddString(const std::string& key, std::optional<std::string> default_value) {
  KeySpec s;
  s.key = key;
  s.type = ConfigType::string;
  s.required = !default_value.has_value();
  s.default_value.type = ConfigType::string;
  if (default_value) s.default_value.token = *default_value;
  return Insert(std::move(s), "ConfigSchema::AddString");
}

const KeySpec* ConfigSchema::Find(const std::string& key) const {
  const auto it = specs_.find(key);
  return it == specs_.end() ? nullptr : &it->second;
}

// ---------------------------------------------------------------------------
// ParseConfig
// ---------------------------------------------------------------------------
Result<ParsedConfig> ParseConfig(const std::string& input_bytes, const ConfigSchema& schema) {
  if (input_bytes.size() >= 3 && static_cast<unsigned char>(input_bytes[0]) == 0xef &&
      static_cast<unsigned char>(input_bytes[1]) == 0xbb &&
      static_cast<unsigned char>(input_bytes[2]) == 0xbf)
    return LineError(1, "", "UTF-8 byte-order mark is not allowed");

  ParsedConfig cfg;
  std::size_t pos = 0, line_no = 0;
  const std::size_t n = input_bytes.size();
  while (pos < n) {
    ++line_no;
    std::size_t eol = input_bytes.find('\n', pos);
    if (eol == std::string::npos) eol = n;
    const std::string raw = input_bytes.substr(pos, eol - pos);
    pos = eol + 1;

    const std::size_t nul = raw.find('\0');
    if (nul != std::string::npos)
      return LineError(line_no, "", "embedded NUL byte at column " + std::to_string(nul + 1));
    const std::size_t bad = FindInvalidUtf8(raw);
    if (bad != std::string::npos)
      return LineError(line_no, "",
                       "invalid UTF-8 at column " + std::to_string(bad + 1) + " (bytes " +
                           Quote(raw.substr(bad, 4)) + ")");

    const std::string line = Trim(raw);
    if (line.empty() || line[0] == '#') continue;  // blank line or whole-line comment

    const std::size_t eq = line.find('=');
    if (eq == std::string::npos)
      return LineError(line_no, "", "not an assignment (no '='): " + Quote(line));
    const std::string key = Trim(line.substr(0, eq));
    const std::string value = Trim(line.substr(eq + 1));
    if (key.empty()) return LineError(line_no, "", "empty key before '='");
    if (!IsInputKey(key))
      return LineError(line_no, key,
                       "invalid key name (must match [a-z][A-Za-z0-9_]*, ASCII, no whitespace)");
    if (value.empty()) return LineError(line_no, key, "empty value");
    for (char c : value) {
      if (IsAsciiSpace(c))
        return LineError(line_no, key,
                         "value " + Quote(value) +
                             " contains whitespace (extra token; inline comments are not allowed)");
    }
    if (value.find('=') != std::string::npos)
      return LineError(line_no, key, "value " + Quote(value) + " contains a second '='");
    for (char c : value) {
      if (static_cast<unsigned char>(c) >= 0x80)
        return LineError(line_no, key, "value " + Quote(value) + " contains non-ASCII bytes");
    }

    const KeySpec* spec = schema.Find(key);
    if (!spec) {
      std::string hint;
      for (const auto& kv : schema.specs()) {
        const KeySpec& s = kv.second;
        if (s.unit_suffix.empty()) continue;
        const std::string stem = s.key.substr(0, s.key.size() - s.unit_suffix.size());
        if (key.size() > stem.size() + 1 && key.compare(0, stem.size() + 1, stem + "_") == 0) {
          hint = " (unit mismatch: the schema declares " + Quote(s.key) + " with unit suffix " +
                 Quote(s.unit_suffix) + ")";
          break;
        }
      }
      return LineError(line_no, key, "unknown key" + hint);
    }
    const auto previous = cfg.values_.find(key);
    if (previous != cfg.values_.end())
      return LineError(line_no, key,
                       "duplicate key (first assigned on line " +
                           std::to_string(previous->second.line) + ")");

    ParsedConfig::Stored stored;
    std::string why;
    if (!ConvertText(*spec, value, &stored.value, &why))
      return LineError(line_no, key, why + " [" + ConfigTypeName(spec->type) + " value " +
                                         Quote(value) + "]");
    stored.line = line_no;
    cfg.values_.emplace(key, std::move(stored));
  }

  // Required keys, then defaults (schema order = ascending byte order).
  for (const auto& kv : schema.specs()) {
    const KeySpec& s = kv.second;
    if (cfg.values_.count(s.key)) continue;
    if (s.required)
      return MakeError(Code::invalid_input, kParseOp,
                       "key " + Quote(s.key) + " (no line): required " +
                           ConfigTypeName(s.type) + " key is missing");
    ParsedConfig::Stored stored;
    stored.value = s.default_value;
    stored.line = 0;
    cfg.values_.emplace(s.key, std::move(stored));
  }

  // Canonical resolved text: std::map iterates in ascending std::string
  // order, which for ASCII keys is ascending byte order.
  std::string canonical;
  for (const auto& kv : cfg.values_) canonical += kv.first + "=" + FormatValue(kv.second.value) + "\n";
  cfg.input_bytes_ = input_bytes;
  cfg.input_sha256_ = Sha256Hex(input_bytes);
  cfg.canonical_text_ = std::move(canonical);
  cfg.canonical_sha256_ = Sha256Hex(cfg.canonical_text_);
  return cfg;
}

// ---------------------------------------------------------------------------
// ParsedConfig accessors
// ---------------------------------------------------------------------------
Result<const ParsedConfig::Stored*> ParsedConfig::Lookup(const std::string& key, ConfigType want,
                                                         const char* operation) const {
  const auto it = values_.find(key);
  if (it == values_.end())
    return MakeError(Code::invalid_input, operation,
                     "key " + Quote(key) + " (no line): not declared in the schema");
  if (it->second.value.type != want)
    return MakeError(Code::invalid_input, operation,
                     "key " + Quote(key) + " (line " + std::to_string(it->second.line) +
                         "): declared as " + ConfigTypeName(it->second.value.type) +
                         ", requested as " + ConfigTypeName(want));
  return &it->second;
}

Result<double> ParsedConfig::GetReal(const std::string& key) const {
  auto r = Lookup(key, ConfigType::real, "ParsedConfig::GetReal");
  if (!r.ok()) return r.error();
  return r.value()->value.real;
}

Result<std::uint64_t> ParsedConfig::GetCount(const std::string& key) const {
  auto r = Lookup(key, ConfigType::count, "ParsedConfig::GetCount");
  if (!r.ok()) return r.error();
  return r.value()->value.count;
}

Result<std::int64_t> ParsedConfig::GetInteger(const std::string& key) const {
  auto r = Lookup(key, ConfigType::integer, "ParsedConfig::GetInteger");
  if (!r.ok()) return r.error();
  return r.value()->value.integer;
}

Result<std::string> ParsedConfig::GetEnumeration(const std::string& key) const {
  auto r = Lookup(key, ConfigType::enumeration, "ParsedConfig::GetEnumeration");
  if (!r.ok()) return r.error();
  return r.value()->value.token;
}

Result<bool> ParsedConfig::GetBoolean(const std::string& key) const {
  auto r = Lookup(key, ConfigType::boolean, "ParsedConfig::GetBoolean");
  if (!r.ok()) return r.error();
  return r.value()->value.boolean;
}

Result<std::string> ParsedConfig::GetString(const std::string& key) const {
  auto r = Lookup(key, ConfigType::string, "ParsedConfig::GetString");
  if (!r.ok()) return r.error();
  return r.value()->value.token;
}

Result<std::size_t> ParsedConfig::SourceLine(const std::string& key) const {
  const auto it = values_.find(key);
  if (it == values_.end())
    return MakeError(Code::invalid_input, "ParsedConfig::SourceLine",
                     "key " + Quote(key) + " (no line): not declared in the schema");
  return it->second.line;
}

}  // namespace AMPS::MHD
