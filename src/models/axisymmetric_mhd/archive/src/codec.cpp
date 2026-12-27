// codec.cpp -- implementation of amps_mhd/schema.hpp.
//
// Pure functions of bytes and values (proposal v3, Appendix C1/C2).  This
// file performs NO file-system access of any kind: it is linked into both
// the read-only reader and the writer, and the dependency test checks that
// it references neither a file-opening nor a file-modifying function.
//
// Every rule is commented with the paragraph of the proposal it comes from.
// "Strict reading" marks a place where the proposal is silent and the
// narrower interpretation was chosen (listed in archive/README.md).
#include "amps_mhd/schema.hpp"

#include <cmath>
#include <cstring>
#include <limits>
#include <locale>
#include <set>
#include <sstream>

#include "amps_mhd/sha256.hpp"

namespace AMPS::MHD::Archive {

namespace {

const char* const kCodecOperation = "archive codec";

Error Bare(Code code, const std::string& problem) {
  return MakeError(code, kCodecOperation, problem);
}

bool IsDigit(char c) { return c >= '0' && c <= '9'; }
bool IsLower(char c) { return c >= 'a' && c <= 'z'; }
bool IsUpper(char c) { return c >= 'A' && c <= 'Z'; }

bool EndsWith(const std::string& text, const std::string& suffix) {
  return text.size() >= suffix.size() &&
         text.compare(text.size() - suffix.size(), suffix.size(), suffix) == 0;
}

bool StartsWith(const std::string& text, const std::string& prefix) {
  return text.size() >= prefix.size() && text.compare(0, prefix.size(), prefix) == 0;
}

// Split at every occurrence of `sep`; "a,,b" yields an empty middle piece and
// "" yields one empty piece, so that callers can reject empty components.
std::vector<std::string> Split(const std::string& text, char sep) {
  std::vector<std::string> out;
  std::size_t begin = 0;
  for (;;) {
    const std::size_t at = text.find(sep, begin);
    if (at == std::string::npos) {
      out.push_back(text.substr(begin));
      return out;
    }
    out.push_back(text.substr(begin, at - begin));
    begin = at + 1;
  }
}

// Printable form of a byte string for error messages (never echoes control
// characters into a log).
std::string Quote(const std::string& text) {
  std::string out = "'";
  const std::size_t limit = 80;
  for (std::size_t i = 0; i < text.size() && i < limit; ++i) {
    const unsigned char c = static_cast<unsigned char>(text[i]);
    if (c >= 0x20 && c < 0x7f && c != '\'') {
      out.push_back(static_cast<char>(c));
    } else {
      static const char* const hex = "0123456789abcdef";
      out += "\\x";
      out.push_back(hex[c >> 4]);
      out.push_back(hex[c & 0x0f]);
    }
  }
  if (text.size() > limit) out += "...";
  out.push_back('\'');
  return out;
}

// First control character (C0 or DEL) of `text` other than those in `allowed`,
// or npos.
std::size_t FirstControl(const std::string& text, const char* allowed) {
  for (std::size_t i = 0; i < text.size(); ++i) {
    const unsigned char c = static_cast<unsigned char>(text[i]);
    if (c < 0x20 || c == 0x7f) {
      if (allowed != nullptr && c != 0 && std::strchr(allowed, static_cast<char>(c)) != nullptr) {
        continue;
      }
      return i;
    }
  }
  return std::string::npos;
}

// Syntactic rules of one metadata value (C1: "no tabs or newlines inside
// values"; strict reading: no control character at all, no leading or
// trailing space, well-formed UTF-8, bounded length).  Returns an empty
// string when the value is acceptable, otherwise the reason.
std::string ValueProblem(const std::string& value) {
  if (value.size() > kMaxValueBytes) return "value longer than the format limit";
  const std::size_t control = FirstControl(value, nullptr);
  if (control != std::string::npos) {
    const unsigned char c = static_cast<unsigned char>(value[control]);
    if (c == '\t') return "tab inside a value";
    if (c == '\r') return "carriage return inside a value (CR-LF line ending?)";
    if (c == '\n') return "newline inside a value";
    return "control character inside a value";
  }
  if (!IsValidUtf8(value)) return "value is not well-formed UTF-8";
  if (!value.empty() && (value.front() == ' ' || value.back() == ' ')) {
    return "value starts or ends with a space";
  }
  return std::string();
}

// The 3x3 determinant and orthonormality defect of a row-major matrix.
double Determinant3(const std::array<double, 9>& q) {
  return q[0] * (q[4] * q[8] - q[5] * q[7]) - q[1] * (q[3] * q[8] - q[5] * q[6]) +
         q[2] * (q[3] * q[7] - q[4] * q[6]);
}

}  // namespace

// ---------------------------------------------------------------------------
// Errors with context
// ---------------------------------------------------------------------------
Error MakeArchiveError(Code code, const std::string& operation, const std::string& requested,
                       const std::string& problem, const Where& where) {
  std::string detail = "requested: " + requested + "; problem: " + problem;
  if (!where.file.empty()) detail += "; file: " + where.file;
  if (!where.record.empty()) detail += "; record: " + where.record;
  if (where.cut >= 0) detail += "; cut: " + FormatU64(static_cast<std::uint64_t>(where.cut));
  return MakeError(code, operation, detail);
}

Error WithContext(const Error& bare, const std::string& operation, const std::string& requested,
                  const Where& where) {
  Error out = MakeArchiveError(bare.code, operation, requested, bare.detail, where);
  out.index = bare.index;
  return out;
}

// ---------------------------------------------------------------------------
// Enumerations
// ---------------------------------------------------------------------------
const char* KindName(Kind kind) {
  switch (kind) {
    case Kind::array: return "array";
    case Kind::meta: return "meta";
    case Kind::table: return "table";
    case Kind::config: return "config";
  }
  return "unknown";
}

const char* DTypeName(DType dtype) {
  switch (dtype) {
    case DType::f64: return "f64";
    case DType::u64: return "u64";
    case DType::u32: return "u32";
    case DType::u8: return "u8";
    case DType::utf8: return "utf8";
  }
  return "unknown";
}

bool ParseKind(const std::string& token, Kind* out) {
  for (Kind k : {Kind::array, Kind::meta, Kind::table, Kind::config}) {
    if (token == KindName(k)) {
      *out = k;
      return true;
    }
  }
  return false;
}

bool ParseDType(const std::string& token, DType* out) {
  for (DType d : {DType::f64, DType::u64, DType::u32, DType::u8, DType::utf8}) {
    if (token == DTypeName(d)) {
      *out = d;
      return true;
    }
  }
  return false;
}

std::uint64_t DTypeSize(DType dtype) {
  switch (dtype) {
    case DType::f64: return 8;
    case DType::u64: return 8;
    case DType::u32: return 4;
    case DType::u8: return 1;
    case DType::utf8: return 0;
  }
  return 0;
}

// ---------------------------------------------------------------------------
// Scalars and tokens
// ---------------------------------------------------------------------------
std::string FormatU64(std::uint64_t value) {
  // Hand-written so that no locale (digit grouping) can ever interfere.
  char buffer[24];
  std::size_t at = sizeof buffer;
  do {
    buffer[--at] = static_cast<char>('0' + (value % 10u));
    value /= 10u;
  } while (value != 0);
  return std::string(buffer + at, sizeof buffer - at);
}

Result<std::uint64_t> ParseU64(const std::string& text) {
  // C1: "decimal integers with no padding".
  if (text.empty()) return Bare(Code::corrupt, "empty integer");
  if (text.size() > 20) return Bare(Code::corrupt, "integer " + Quote(text) + " has too many digits");
  for (char c : text) {
    if (!IsDigit(c)) return Bare(Code::corrupt, "integer " + Quote(text) + " is not decimal digits");
  }
  if (text.size() > 1 && text[0] == '0') {
    return Bare(Code::corrupt, "integer " + Quote(text) + " is padded with a leading zero");
  }
  std::uint64_t value = 0;
  const std::uint64_t max = std::numeric_limits<std::uint64_t>::max();
  for (char c : text) {
    const std::uint64_t digit = static_cast<std::uint64_t>(c - '0');
    if (value > (max - digit) / 10u) {
      return Bare(Code::corrupt, "integer " + Quote(text) + " overflows 64 bits");
    }
    value = value * 10u + digit;
  }
  return value;
}

Result<std::string> FormatF64(double value) {
  // C1: "floating numbers in the C locale with round-trip precision".
  // Strict reading: exactly one spelling per value, the "%.17g" rendering.
  if (!std::isfinite(value)) {
    return Bare(Code::invalid_input, "a non-finite number cannot be stored in metadata");
  }
  std::ostringstream os;
  os.imbue(std::locale::classic());  // never the process locale
  os.precision(17);                  // default float field == "%.17g"
  os << value;
  return os.str();
}

Result<double> ParseF64(const std::string& text) {
  if (text.empty()) return Bare(Code::corrupt, "empty number");
  if (text.size() > 32) return Bare(Code::corrupt, "number " + Quote(text) + " is too long");
  // Only the characters "%.17g" can produce for a finite value.  This rejects
  // nan, inf, hexadecimal floats, a comma decimal separator and blanks before
  // any conversion is attempted.
  for (char c : text) {
    if (!(IsDigit(c) || c == '-' || c == '+' || c == '.' || c == 'e')) {
      return Bare(Code::corrupt, "number " + Quote(text) + " is not a finite decimal number");
    }
  }
  std::istringstream is(text);
  is.imbue(std::locale::classic());
  double value = 0.0;
  is >> value;
  if (is.fail() || is.peek() != std::istringstream::traits_type::eof() || !std::isfinite(value)) {
    return Bare(Code::corrupt, "number " + Quote(text) + " cannot be converted to a finite binary64");
  }
  Result<std::string> canonical = FormatF64(value);
  if (!canonical.ok() || canonical.value() != text) {
    return Bare(Code::corrupt,
                "number " + Quote(text) + " does not round-trip: the canonical text of its value is " +
                    (canonical.ok() ? Quote(canonical.value()) : std::string("undefined")));
  }
  return value;
}

bool IsDigestHex(const std::string& text) {
  if (text.size() != kDigestHexLength) return false;
  for (char c : text) {
    if (!(IsDigit(c) || (c >= 'a' && c <= 'f'))) return false;
  }
  return true;
}

bool IsKey(const std::string& text) {
  if (text.empty() || text.size() > kMaxKeyBytes) return false;
  if (!(IsLower(text[0]) || IsUpper(text[0]) || text[0] == '_')) return false;
  for (char c : text) {
    if (!(IsLower(c) || IsUpper(c) || IsDigit(c) || c == '_')) return false;
  }
  return true;
}

bool IsIdentifier(const std::string& text) {
  if (text.empty() || text.size() > kMaxIdentifierBytes) return false;
  for (char c : text) {
    if (!(IsLower(c) || IsUpper(c) || IsDigit(c) || c == '_' || c == '.' || c == '+' || c == '/' ||
          c == ':' || c == '@' || c == ',' || c == '-')) {
      return false;
    }
  }
  return true;
}

bool IsValidUtf8(const std::string& bytes) {
  // Unicode Table 3-7 (well-formed UTF-8 byte sequences).
  const std::size_t n = bytes.size();
  std::size_t i = 0;
  while (i < n) {
    const unsigned char c0 = static_cast<unsigned char>(bytes[i]);
    if (c0 < 0x80) {
      ++i;
      continue;
    }
    std::size_t extra = 0;
    unsigned char lo = 0x80, hi = 0xbf;  // admissible range of the second byte
    if (c0 >= 0xc2 && c0 <= 0xdf) {
      extra = 1;
    } else if (c0 == 0xe0) {
      extra = 2;
      lo = 0xa0;
    } else if ((c0 >= 0xe1 && c0 <= 0xec) || c0 == 0xee || c0 == 0xef) {
      extra = 2;
    } else if (c0 == 0xed) {
      extra = 2;
      hi = 0x9f;  // excludes the surrogates
    } else if (c0 == 0xf0) {
      extra = 3;
      lo = 0x90;
    } else if (c0 >= 0xf1 && c0 <= 0xf3) {
      extra = 3;
    } else if (c0 == 0xf4) {
      extra = 3;
      hi = 0x8f;  // nothing above U+10FFFF
    } else {
      return false;
    }
    if (extra > n - 1 - i) return false;  // truncated sequence
    const unsigned char c1 = static_cast<unsigned char>(bytes[i + 1]);
    if (c1 < lo || c1 > hi) return false;
    for (std::size_t k = 2; k <= extra; ++k) {
      const unsigned char ck = static_cast<unsigned char>(bytes[i + k]);
      if (ck < 0x80 || ck > 0xbf) return false;
    }
    i += extra + 1;
  }
  return true;
}

// ---------------------------------------------------------------------------
// Metadata
// ---------------------------------------------------------------------------
Status Metadata::Set(const std::string& key, const std::string& value) {
  if (!IsKey(key)) {
    return Bare(Code::invalid_input, "metadata key " + Quote(key) + " is not an ASCII identifier");
  }
  if (entries_.count(key) != 0) {
    return Bare(Code::invalid_input, "metadata key '" + key + "' is set twice");
  }
  const std::string problem = ValueProblem(value);
  if (!problem.empty()) {
    return Bare(Code::invalid_input, "key '" + key + "': " + problem);
  }
  entries_[key] = value;
  return Status::Ok();
}

Status Metadata::SetU64(const std::string& key, std::uint64_t value) {
  return Set(key, FormatU64(value));
}

Status Metadata::SetF64(const std::string& key, double value) {
  Result<std::string> text = FormatF64(value);
  if (!text.ok()) return Bare(Code::invalid_input, "key '" + key + "': " + text.error().detail);
  return Set(key, text.value());
}

Status Metadata::SetIdentifier(const std::string& key, const std::string& token) {
  if (!IsIdentifier(token)) {
    return Bare(Code::invalid_input,
                "key '" + key + "': " + Quote(token) + " is not an identifier token");
  }
  return Set(key, token);
}

Status Metadata::SetDigest(const std::string& key, const std::string& hex) {
  if (!IsDigestHex(hex)) {
    return Bare(Code::invalid_input,
                "key '" + key + "': " + Quote(hex) + " is not 64 lowercase hex characters");
  }
  return Set(key, hex);
}

Status Metadata::SetF64List(const std::string& key, const std::vector<double>& values) {
  if (values.empty()) return Bare(Code::invalid_input, "key '" + key + "': empty numeric vector");
  std::string joined;
  for (std::size_t i = 0; i < values.size(); ++i) {
    Result<std::string> text = FormatF64(values[i]);
    if (!text.ok()) return Bare(Code::invalid_input, "key '" + key + "': " + text.error().detail);
    if (i != 0) joined.push_back(' ');  // C1: "a single space between vector components"
    joined += text.value();
  }
  return Set(key, joined);
}

Status Metadata::SetU64List(const std::string& key, const std::vector<std::uint64_t>& values) {
  if (values.empty()) return Bare(Code::invalid_input, "key '" + key + "': empty numeric vector");
  std::string joined;
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (i != 0) joined.push_back(' ');
    joined += FormatU64(values[i]);
  }
  return Set(key, joined);
}

Status Metadata::SetIdentifierList(const std::string& key, const std::vector<std::string>& tokens) {
  if (tokens.size() > kMaxListEntries) {
    return Bare(Code::invalid_input, "key '" + key + "': more list entries than the format limit");
  }
  std::set<std::string> seen;
  std::string joined;
  for (std::size_t i = 0; i < tokens.size(); ++i) {
    if (!IsIdentifier(tokens[i])) {
      return Bare(Code::invalid_input,
                  "key '" + key + "': " + Quote(tokens[i]) + " is not an identifier token");
    }
    if (!seen.insert(tokens[i]).second) {
      return Bare(Code::invalid_input, "key '" + key + "': entry '" + tokens[i] + "' is repeated");
    }
    if (i != 0) joined.push_back(' ');
    joined += tokens[i];
  }
  return Set(key, joined);
}

Result<std::string> Metadata::GetText(const std::string& key) const {
  const auto it = entries_.find(key);
  if (it == entries_.end()) return Bare(Code::corrupt, "required key '" + key + "' is missing");
  if (it->second.empty()) return Bare(Code::corrupt, "key '" + key + "' has an empty value");
  return it->second;
}

Result<std::string> Metadata::GetIdentifier(const std::string& key) const {
  Result<std::string> text = GetText(key);
  if (!text.ok()) return text;
  if (!IsIdentifier(text.value())) {
    return Bare(Code::corrupt,
                "key '" + key + "': " + Quote(text.value()) + " is not an identifier token");
  }
  return text;
}

Result<std::string> Metadata::GetDigest(const std::string& key) const {
  Result<std::string> text = GetText(key);
  if (!text.ok()) return text;
  if (!IsDigestHex(text.value())) {
    return Bare(Code::corrupt,
                "key '" + key + "': " + Quote(text.value()) + " is not 64 lowercase hex characters");
  }
  return text;
}

Result<std::uint64_t> Metadata::GetU64(const std::string& key) const {
  Result<std::string> text = GetText(key);
  if (!text.ok()) return text.error();
  Result<std::uint64_t> value = ParseU64(text.value());
  if (!value.ok()) return Bare(Code::corrupt, "key '" + key + "': " + value.error().detail);
  return value;
}

Result<double> Metadata::GetF64(const std::string& key) const {
  Result<std::string> text = GetText(key);
  if (!text.ok()) return text.error();
  Result<double> value = ParseF64(text.value());
  if (!value.ok()) return Bare(Code::corrupt, "key '" + key + "': " + value.error().detail);
  return value;
}

Result<std::vector<double>> Metadata::GetF64List(const std::string& key, std::size_t count) const {
  Result<std::string> text = GetText(key);
  if (!text.ok()) return text.error();
  const std::vector<std::string> parts = Split(text.value(), ' ');
  if (parts.size() != count) {
    return Bare(Code::corrupt, "key '" + key + "': expected " + FormatU64(count) +
                                   " components separated by single spaces, found " +
                                   FormatU64(parts.size()));
  }
  std::vector<double> out;
  out.reserve(count);
  for (const std::string& part : parts) {
    // An empty part is a doubled space: rejected by ParseF64 as an empty number.
    Result<double> value = ParseF64(part);
    if (!value.ok()) return Bare(Code::corrupt, "key '" + key + "': " + value.error().detail);
    out.push_back(value.value());
  }
  return out;
}

Result<std::vector<std::uint64_t>> Metadata::GetU64List(const std::string& key,
                                                         std::size_t count) const {
  Result<std::string> text = GetText(key);
  if (!text.ok()) return text.error();
  const std::vector<std::string> parts = Split(text.value(), ' ');
  if (parts.size() != count) {
    return Bare(Code::corrupt, "key '" + key + "': expected " + FormatU64(count) +
                                   " components separated by single spaces, found " +
                                   FormatU64(parts.size()));
  }
  std::vector<std::uint64_t> out;
  out.reserve(count);
  for (const std::string& part : parts) {
    Result<std::uint64_t> value = ParseU64(part);
    if (!value.ok()) return Bare(Code::corrupt, "key '" + key + "': " + value.error().detail);
    out.push_back(value.value());
  }
  return out;
}

Result<std::vector<std::string>> Metadata::GetIdentifierList(const std::string& key) const {
  const auto it = entries_.find(key);
  if (it == entries_.end()) return Bare(Code::corrupt, "required key '" + key + "' is missing");
  std::vector<std::string> out;
  if (it->second.empty()) return out;  // the empty list
  const std::vector<std::string> parts = Split(it->second, ' ');
  if (parts.size() > kMaxListEntries) {
    return Bare(Code::corrupt, "key '" + key + "': more list entries than the format limit");
  }
  std::set<std::string> seen;
  for (const std::string& part : parts) {
    if (!IsIdentifier(part)) {
      return Bare(Code::corrupt, "key '" + key + "': " + Quote(part) +
                                     " is not an identifier token (entries are separated by "
                                     "single spaces)");
    }
    if (!seen.insert(part).second) {
      return Bare(Code::corrupt, "key '" + key + "': entry '" + part + "' is repeated");
    }
    out.push_back(part);
  }
  return out;
}

Status Metadata::RequireExactKeys(const std::vector<std::string>& keys) const {
  std::set<std::string> allowed(keys.begin(), keys.end());
  for (const std::string& key : keys) {
    if (entries_.count(key) == 0) {
      return Bare(Code::corrupt, "required key '" + key + "' is missing");
    }
  }
  for (const auto& entry : entries_) {
    if (allowed.count(entry.first) == 0) {
      return Bare(Code::corrupt, "unknown key '" + entry.first + "' (the key set is closed)");
    }
  }
  return Status::Ok();
}

std::string Metadata::Format() const {
  std::string out;
  for (const auto& entry : entries_) {
    out += entry.first;
    out.push_back('=');
    out += entry.second;
    out.push_back('\n');
  }
  return out;
}

Result<Metadata> ParseMetadata(const std::string& bytes) {
  if (bytes.size() > kMaxMetadataBytes) {
    return Bare(Code::corrupt, "metadata larger than the format limit");
  }
  if (bytes.empty()) return Bare(Code::corrupt, "metadata is empty");
  if (bytes.back() != '\n') {
    return Bare(Code::corrupt, "metadata does not end with LF (missing final LF)");
  }
  Metadata out;
  std::string previous_key;
  bool have_previous = false;
  std::size_t line_number = 0;
  std::size_t begin = 0;
  while (begin < bytes.size()) {
    ++line_number;
    const std::size_t end = bytes.find('\n', begin);  // exists: the last byte is LF
    const std::string line = bytes.substr(begin, end - begin);
    begin = end + 1;
    const std::string at = "line " + FormatU64(line_number) + ": ";
    if (line.empty()) return Bare(Code::corrupt, at + "blank line");
    const std::size_t equals = line.find('=');
    if (equals == std::string::npos) {
      return Bare(Code::corrupt, at + "not a key=value record: " + Quote(line));
    }
    const std::string key = line.substr(0, equals);
    const std::string value = line.substr(equals + 1);
    if (!IsKey(key)) {
      return Bare(Code::corrupt, at + "key " + Quote(key) + " is not an ASCII identifier");
    }
    const std::string problem = ValueProblem(value);
    if (!problem.empty()) return Bare(Code::corrupt, at + "key '" + key + "': " + problem);
    // C1: "Keys are unique ASCII identifiers in bytewise sorted order".
    if (out.Has(key)) return Bare(Code::corrupt, at + "duplicate key '" + key + "'");
    if (have_previous && !(previous_key < key)) {
      return Bare(Code::corrupt, at + "key '" + key + "' is not in bytewise sorted order (follows '" +
                                     previous_key + "')");
    }
    const Status set = out.Set(key, value);
    if (!set.ok()) return Bare(Code::corrupt, at + set.error().detail);
    previous_key = key;
    have_previous = true;
  }
  return out;
}

// ---------------------------------------------------------------------------
// Text records
// ---------------------------------------------------------------------------
namespace {

Status ValidateTextCommon(const std::string& bytes, const char* allowed_controls) {
  if (bytes.size() > kMaxTextBytes) return Bare(Code::corrupt, "text larger than the format limit");
  if (bytes.empty()) return Bare(Code::corrupt, "text record is empty");
  if (bytes.back() != '\n') return Bare(Code::corrupt, "text does not end with LF");
  const std::size_t control = FirstControl(bytes, allowed_controls);
  if (control != std::string::npos) {
    const unsigned char c = static_cast<unsigned char>(bytes[control]);
    return Bare(Code::corrupt, std::string(c == '\r' ? "carriage return (CR-LF line ending?)"
                                                     : "control character") +
                                   " at byte " + FormatU64(control));
  }
  if (!IsValidUtf8(bytes)) return Bare(Code::corrupt, "text is not well-formed UTF-8");
  return Status::Ok();
}

}  // namespace

Status ValidateTextRecord(const std::string& bytes) { return ValidateTextCommon(bytes, "\n"); }

Status ValidateTable(const std::string& bytes) {
  const Status common = ValidateTextCommon(bytes, "\n\t");
  if (!common.ok()) return common;
  std::size_t columns = 0;
  std::size_t line_number = 0;
  std::size_t begin = 0;
  while (begin < bytes.size()) {
    ++line_number;
    const std::size_t end = bytes.find('\n', begin);
    // Count fields and reject empty ones without copying the line.
    std::size_t fields = 1;
    std::size_t field_begin = begin;
    for (std::size_t i = begin; i <= end; ++i) {
      if (i == end || bytes[i] == '\t') {
        if (i == field_begin) {
          return Bare(Code::corrupt, "table line " + FormatU64(line_number) + ": empty field");
        }
        if (i != end) ++fields;
        field_begin = i + 1;
      }
    }
    if (line_number == 1) {
      columns = fields;
    } else if (fields != columns) {
      return Bare(Code::corrupt, "table line " + FormatU64(line_number) + ": " + FormatU64(fields) +
                                     " fields, the header has " + FormatU64(columns));
    }
    begin = end + 1;
  }
  return Status::Ok();
}

// ---------------------------------------------------------------------------
// Inventory
// ---------------------------------------------------------------------------
bool operator==(const IndexRow& a, const IndexRow& b) {
  return a.path == b.path && a.kind == b.kind && a.dtype == b.dtype && a.shape == b.shape &&
         a.unit == b.unit && a.bytes == b.bytes && a.sha256 == b.sha256;
}

Status ValidateRelativePath(const std::string& path) {
  // C1: "Disallow absolute paths, symbolic links, duplicate records, parent
  // traversal".  Symbolic links are a property of the tree and are checked by
  // the reader; everything about the NAME is checked here.
  if (path.empty()) return Bare(Code::corrupt, "empty path");
  if (path.size() > kMaxPathBytes) return Bare(Code::corrupt, "path longer than the format limit");
  if (path[0] == '/') return Bare(Code::corrupt, "absolute path " + Quote(path));
  for (char c : path) {
    if (!(IsLower(c) || IsUpper(c) || IsDigit(c) || c == '.' || c == '_' || c == '-' || c == '/')) {
      return Bare(Code::corrupt, "path " + Quote(path) + " contains a character outside "
                                                          "[A-Za-z0-9._-/]");
    }
  }
  const std::vector<std::string> parts = Split(path, '/');
  if (parts.size() > kMaxPathDepth) return Bare(Code::corrupt, "path " + Quote(path) + " is too deep");
  for (const std::string& part : parts) {
    if (part.empty()) return Bare(Code::corrupt, "path " + Quote(path) + " has an empty component");
    if (part == "..") return Bare(Code::corrupt, "parent traversal in path " + Quote(path));
    if (part == ".") return Bare(Code::corrupt, "path " + Quote(path) + " has a '.' component");
    if (part[0] == '.' || part[0] == '-') {
      return Bare(Code::corrupt, "path " + Quote(path) + " has a component starting with '.' or '-'");
    }
  }
  return Status::Ok();
}

bool IsUnit(const std::string& text) {
  if (text.empty() || text.size() > kMaxUnitBytes) return false;
  for (char c : text) {
    if (c < 0x21 || c > 0x7e) return false;
  }
  return true;
}

Result<std::uint64_t> ElementCount(const std::vector<std::uint64_t>& shape) {
  if (shape.empty()) return Bare(Code::corrupt, "an array needs at least one extent");
  if (shape.size() > kMaxRank) return Bare(Code::corrupt, "more array dimensions than the format limit");
  const std::uint64_t max = std::numeric_limits<std::uint64_t>::max();
  std::uint64_t count = 1;
  for (std::uint64_t extent : shape) {
    if (extent == 0) return Bare(Code::corrupt, "zero array extent");
    if (count > max / extent) {
      return Bare(Code::corrupt, "integer overflow in the product of the shape " + FormatShape(shape));
    }
    count *= extent;
  }
  return count;
}

Status ValidateIndexRow(const IndexRow& row) {
  const Status path = ValidateRelativePath(row.path);
  if (!path.ok()) return path;
  const std::string who = "record '" + row.path + "': ";
  if (!IsDigestHex(row.sha256)) {
    return Bare(Code::corrupt, who + "sha256 is not 64 lowercase hex characters");
  }
  if (row.kind == Kind::array) {
    // C2: "Files containing binary arrays have suffix `.bin`".
    if (row.dtype == DType::utf8) return Bare(Code::corrupt, who + "an array cannot have dtype utf8");
    if (!EndsWith(row.path, ".bin")) return Bare(Code::corrupt, who + "an array file must end with .bin");
    if (!IsUnit(row.unit) || row.unit == "-") {
      return Bare(Code::corrupt, who + "an array needs a unit (1 for a pure number)");
    }
    Result<std::uint64_t> count = ElementCount(row.shape);
    if (!count.ok()) return Bare(Code::corrupt, who + count.error().detail);
    const std::uint64_t size = DTypeSize(row.dtype);
    if (count.value() > std::numeric_limits<std::uint64_t>::max() / size) {
      return Bare(Code::corrupt, who + "integer overflow in the byte count of shape " +
                                     FormatShape(row.shape));
    }
    if (row.bytes != count.value() * size) {
      return Bare(Code::corrupt, who + "byte count " + FormatU64(row.bytes) +
                                     " is inconsistent with dtype " + DTypeName(row.dtype) +
                                     " and shape " + FormatShape(row.shape) + " (" +
                                     FormatU64(count.value() * size) + " bytes)");
    }
    return Status::Ok();
  }
  // Text records (C1: "Shapes are ... `-` for text").  Strict reading: text
  // carries dtype utf8, shape `-`, unit `-`, and a suffix that matches its
  // kind, so that a file's role can never be confused by renaming it.
  if (row.dtype != DType::utf8) {
    return Bare(Code::corrupt, who + "kind " + KindName(row.kind) + " requires dtype utf8");
  }
  if (!row.shape.empty()) return Bare(Code::corrupt, who + "text must have shape '-'");
  if (row.unit != "-") return Bare(Code::corrupt, who + "text must have unit '-'");
  const char* suffix = row.kind == Kind::table ? ".tsv" : ".txt";
  if (!EndsWith(row.path, suffix)) {
    return Bare(Code::corrupt, who + "kind " + KindName(row.kind) + " requires the suffix " + suffix);
  }
  if (row.bytes == 0) return Bare(Code::corrupt, who + "empty text record");
  const std::uint64_t limit = row.kind == Kind::meta ? kMaxMetadataBytes : kMaxTextBytes;
  if (row.bytes > limit) return Bare(Code::corrupt, who + "text record larger than the format limit");
  return Status::Ok();
}

std::string FormatShape(const std::vector<std::uint64_t>& shape) {
  if (shape.empty()) return "-";
  std::string out;
  for (std::size_t i = 0; i < shape.size(); ++i) {
    if (i != 0) out.push_back(',');
    out += FormatU64(shape[i]);
  }
  return out;
}

std::string FormatIndexRow(const IndexRow& row) {
  std::string out = row.path;
  out.push_back('\t');
  out += KindName(row.kind);
  out.push_back('\t');
  out += DTypeName(row.dtype);
  out.push_back('\t');
  out += FormatShape(row.shape);
  out.push_back('\t');
  out += row.unit;
  out.push_back('\t');
  out += FormatU64(row.bytes);
  out.push_back('\t');
  out += row.sha256;
  out.push_back('\n');
  return out;
}

namespace {

// Rules on the SET of rows shared by FormatIndex and ParseIndex.  `line_of`
// maps a row number to the text used in error messages.
Status ValidateIndexRows(const std::vector<IndexRow>& rows, const std::string& root_name) {
  std::set<std::string> paths;
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const IndexRow& row = rows[i];
    const std::string at = "index row " + FormatU64(i + 1) + ": ";
    const Status valid = ValidateIndexRow(row);
    if (!valid.ok()) return Bare(valid.error().code, at + valid.error().detail);
    // C1: "Only the root metadata and seal fall outside the inventory" (and
    // the inventory itself, whose hash it cannot contain).
    if (row.path == kIndexName || row.path == kSealName || row.path == root_name) {
      return Bare(Code::corrupt, at + "reserved name '" + row.path + "' listed in the inventory");
    }
    // C1: "Disallow ... duplicate records" and "Sort rows by relative path".
    if (!paths.insert(row.path).second) {
      return Bare(Code::corrupt, at + "duplicate record '" + row.path + "'");
    }
    if (i > 0 && !(rows[i - 1].path < row.path)) {
      return Bare(Code::corrupt, at + "rows are not sorted by path ('" + row.path + "' follows '" +
                                     rows[i - 1].path + "')");
    }
  }
  // A path cannot be a file and a directory of another record at once.
  for (const IndexRow& row : rows) {
    for (std::size_t at = row.path.find('/'); at != std::string::npos;
         at = row.path.find('/', at + 1)) {
      if (paths.count(row.path.substr(0, at)) != 0) {
        return Bare(Code::corrupt, "record '" + row.path.substr(0, at) +
                                       "' is also a directory of record '" + row.path + "'");
      }
    }
  }
  return Status::Ok();
}

}  // namespace

Result<std::string> FormatIndex(const std::vector<IndexRow>& rows, const std::string& root_name) {
  const Status valid = ValidateIndexRows(rows, root_name);
  if (!valid.ok()) return valid.error();
  std::string out = kIndexHeader;
  for (const IndexRow& row : rows) out += FormatIndexRow(row);
  return out;
}

Result<std::vector<IndexRow>> ParseIndex(const std::string& bytes, const std::string& root_name) {
  if (bytes.size() > kMaxIndexBytes) return Bare(Code::corrupt, "index larger than the format limit");
  const std::string header = kIndexHeader;
  if (bytes.empty()) return Bare(Code::corrupt, "index is empty");
  if (bytes.back() != '\n') return Bare(Code::corrupt, "index does not end with LF");
  if (!StartsWith(bytes, header)) {
    return Bare(Code::corrupt, "index line 1: header is not "
                               "path<TAB>kind<TAB>dtype<TAB>shape<TAB>unit<TAB>bytes<TAB>sha256");
  }
  std::vector<IndexRow> rows;
  std::size_t line_number = 1;
  std::size_t begin = header.size();
  while (begin < bytes.size()) {
    ++line_number;
    const std::size_t end = bytes.find('\n', begin);
    const std::string line = bytes.substr(begin, end - begin);
    begin = end + 1;
    const std::string at = "index line " + FormatU64(line_number) + ": ";
    if (line.find('\r') != std::string::npos) {
      return Bare(Code::corrupt, at + "carriage return (CR-LF line ending?)");
    }
    const std::vector<std::string> fields = Split(line, '\t');
    if (fields.size() != 7) {
      return Bare(Code::corrupt, at + "expected 7 tab-separated fields, found " +
                                     FormatU64(fields.size()));
    }
    for (const std::string& field : fields) {
      if (field.empty()) return Bare(Code::corrupt, at + "empty field");
    }
    IndexRow row;
    row.path = fields[0];
    const Status path = ValidateRelativePath(row.path);
    if (!path.ok()) return Bare(Code::corrupt, at + path.error().detail);
    if (!ParseKind(fields[1], &row.kind)) {
      return Bare(Code::corrupt, at + "unknown kind " + Quote(fields[1]));
    }
    if (!ParseDType(fields[2], &row.dtype)) {
      return Bare(Code::corrupt, at + "unknown dtype " + Quote(fields[2]));
    }
    if (fields[3] != "-") {
      const std::vector<std::string> extents = Split(fields[3], ',');
      if (extents.size() > kMaxRank) {
        return Bare(Code::corrupt, at + "more array dimensions than the format limit");
      }
      for (const std::string& extent : extents) {
        Result<std::uint64_t> value = ParseU64(extent);
        if (!value.ok()) return Bare(Code::corrupt, at + "shape: " + value.error().detail);
        row.shape.push_back(value.value());
      }
    }
    row.unit = fields[4];
    if (!IsUnit(row.unit)) return Bare(Code::corrupt, at + "malformed unit " + Quote(row.unit));
    Result<std::uint64_t> size = ParseU64(fields[5]);
    if (!size.ok()) return Bare(Code::corrupt, at + "bytes: " + size.error().detail);
    row.bytes = size.value();
    row.sha256 = fields[6];
    rows.push_back(std::move(row));
  }
  const Status valid = ValidateIndexRows(rows, root_name);
  if (!valid.ok()) return valid.error();
  return rows;
}

std::string RowsDigest(const std::vector<IndexRow>& rows, const std::string& path_prefix) {
  Sha256 hash;
  for (const IndexRow& row : rows) {
    if (StartsWith(row.path, path_prefix)) hash.Update(FormatIndexRow(row));
  }
  return DigestHex(hash.Finish());
}

// ---------------------------------------------------------------------------
// Raw arrays
// ---------------------------------------------------------------------------
bool HostBinary64Supported() {
  if (!std::numeric_limits<double>::is_iec559 || sizeof(double) != 8) return false;
  // The integer image of a double must be its IEEE-754 bit pattern.  Checked
  // through memcpy into a 64-bit integer, i.e. in the host's own integer byte
  // order, which is all the shift-based encoders below rely on.
  const double probes[2] = {1.0, -2.5};
  const std::uint64_t expected[2] = {0x3ff0000000000000ull, 0xc004000000000000ull};
  for (int i = 0; i < 2; ++i) {
    std::uint64_t bits = 0;
    std::memcpy(&bits, &probes[i], sizeof bits);
    if (bits != expected[i]) return false;
  }
  return true;
}

void EncodeU64(const std::uint64_t* values, std::size_t count, unsigned char* out) {
  for (std::size_t i = 0; i < count; ++i) {
    const std::uint64_t v = values[i];
    for (unsigned b = 0; b < 8; ++b) {
      out[8 * i + b] = static_cast<unsigned char>((v >> (8 * b)) & 0xffu);  // byte 0 = least significant
    }
  }
}

void EncodeF64(const double* values, std::size_t count, unsigned char* out) {
  for (std::size_t i = 0; i < count; ++i) {
    std::uint64_t bits = 0;
    std::memcpy(&bits, &values[i], sizeof bits);  // bit pattern, see HostBinary64Supported
    EncodeU64(&bits, 1, out + 8 * i);
  }
}

void EncodeU32(const std::uint32_t* values, std::size_t count, unsigned char* out) {
  for (std::size_t i = 0; i < count; ++i) {
    const std::uint32_t v = values[i];
    for (unsigned b = 0; b < 4; ++b) {
      out[4 * i + b] = static_cast<unsigned char>((v >> (8 * b)) & 0xffu);
    }
  }
}

void DecodeU64(const unsigned char* in, std::size_t count, std::uint64_t* values) {
  for (std::size_t i = 0; i < count; ++i) {
    std::uint64_t v = 0;
    for (unsigned b = 0; b < 8; ++b) v |= static_cast<std::uint64_t>(in[8 * i + b]) << (8 * b);
    values[i] = v;
  }
}

void DecodeF64(const unsigned char* in, std::size_t count, double* values) {
  for (std::size_t i = 0; i < count; ++i) {
    std::uint64_t bits = 0;
    DecodeU64(in + 8 * i, 1, &bits);
    std::memcpy(&values[i], &bits, sizeof bits);
  }
}

void DecodeU32(const unsigned char* in, std::size_t count, std::uint32_t* values) {
  for (std::size_t i = 0; i < count; ++i) {
    std::uint32_t v = 0;
    for (unsigned b = 0; b < 4; ++b) v |= static_cast<std::uint32_t>(in[4 * i + b]) << (8 * b);
    values[i] = v;
  }
}

std::int64_t FirstNonFinite(const double* values, std::size_t count) {
  for (std::size_t i = 0; i < count; ++i) {
    if (!std::isfinite(values[i])) return static_cast<std::int64_t>(i);
  }
  return -1;
}

// ---------------------------------------------------------------------------
// amhd-series-1: root metadata
// ---------------------------------------------------------------------------
const std::vector<std::string>& SeriesRootKeys() {
  // C1, third bullet, in the order of the proposal's sentence:
  //   schema, run identifier, inventory digest, code revision and tree
  //   digest, resolved configuration digest, compiler and flags identifier,
  //   number of cuts, geometry, basis, frame identity, origin, physical clock
  //   and conversion identity, triad, handedness, dimensions, tag names,
  //   gamma, mu0, potential, EOS and composition identifiers, coverage and
  //   capability list, declared units.
  // Stored here in ascending bytewise order (a function-local constant; it is
  // initialized once and never modified).
  static const std::vector<std::string> keys = {
      "basis",          "capabilities",     "clock",          "code_revision",
      "code_tree_digest", "compiler",       "composition",    "config_digest",
      "conversion",     "coverage_begin_s", "coverage_end_s", "cuts",
      "dimensions",     "eos",              "frame",          "gamma",
      "geometry",       "handedness",       "index_digest",   "mu0_H_m",
      "origin",         "potential",        "run_id",         "schema",
      "tag_names",      "triad",            "units"};
  return keys;
}

Status ValidateSeriesInfo(const SeriesInfo& info) {
  // Versions and enumerations first: an archive of another schema must be
  // reported as unsupported, not as damaged (C1: "Reject unknown required
  // versions").
  if (info.schema != kSeriesSchema) {
    return Bare(Code::unsupported, "key 'schema': " + Quote(info.schema) +
                                       " is not the supported schema '" + kSeriesSchema + "'");
  }
  if (info.units != kUnitsSI) {
    return Bare(Code::unsupported, "key 'units': " + Quote(info.units) + " (only SI is defined)");
  }
  if (info.geometry != kGeometrySpherical) {
    return Bare(Code::unsupported, "key 'geometry': " + Quote(info.geometry) +
                                       " (only spherical-axisymmetric is defined)");
  }
  if (info.basis != kBasisSpherical) {
    return Bare(Code::unsupported, "key 'basis': " + Quote(info.basis) + " (only " +
                                       kBasisSpherical + " is defined)");
  }
  if (info.handedness != kHandednessRight) {
    return Bare(Code::unsupported, "key 'handedness': " + Quote(info.handedness) +
                                       " (only right is defined)");
  }
  // C1: "The first native reader accepts only a fixed Sun-centered inertial
  // transformation."
  if (info.conversion != kConversionFixedInertial) {
    return Bare(Code::unsupported, "key 'conversion': " + Quote(info.conversion) + " (only " +
                                       kConversionFixedInertial + " is accepted)");
  }
  const struct {
    const char* key;
    const std::string* value;
  } identifiers[] = {{"run_id", &info.run_id},       {"code_revision", &info.code_revision},
                     {"frame", &info.frame},         {"origin", &info.origin},
                     {"clock", &info.clock},         {"potential", &info.potential},
                     {"eos", &info.eos},             {"composition", &info.composition}};
  for (const auto& item : identifiers) {
    if (!IsIdentifier(*item.value)) {
      return Bare(Code::corrupt, std::string("key '") + item.key + "': " + Quote(*item.value) +
                                     " is not an identifier token");
    }
  }
  const struct {
    const char* key;
    const std::string* value;
  } digests[] = {{"index_digest", &info.index_digest},
                 {"code_tree_digest", &info.code_tree_digest},
                 {"config_digest", &info.config_digest}};
  for (const auto& item : digests) {
    if (!IsDigestHex(*item.value)) {
      return Bare(Code::corrupt, std::string("key '") + item.key +
                                     "': not 64 lowercase hex characters");
    }
  }
  if (info.compiler.empty() || !ValueProblem(info.compiler).empty()) {
    return Bare(Code::corrupt, "key 'compiler': empty or malformed text");
  }
  if (info.cuts == 0 || info.cuts > kMaxCuts) {
    return Bare(Code::corrupt, "key 'cuts': " + FormatU64(info.cuts) + " is outside 1.." +
                                   FormatU64(kMaxCuts));
  }
  if (info.nr == 0 || info.ntheta == 0 || info.nr > kMaxExtent || info.ntheta > kMaxExtent) {
    return Bare(Code::corrupt, "key 'dimensions': Nr and Ntheta must be in 1.." +
                                   FormatU64(kMaxExtent));
  }
  for (const std::vector<std::string>* list : {&info.tag_names, &info.capabilities}) {
    const char* key = list == &info.tag_names ? "tag_names" : "capabilities";
    if (list->size() > kMaxListEntries) {
      return Bare(Code::corrupt, std::string("key '") + key + "': more entries than the format limit");
    }
    std::set<std::string> seen;
    for (const std::string& entry : *list) {
      if (!IsIdentifier(entry)) {
        return Bare(Code::corrupt, std::string("key '") + key + "': " + Quote(entry) +
                                       " is not an identifier token");
      }
      if (!seen.insert(entry).second) {
        return Bare(Code::corrupt, std::string("key '") + key + "': entry '" + entry + "' is repeated");
      }
    }
  }
  if (!std::isfinite(info.gamma) || !(info.gamma > 1.0)) {
    return Bare(Code::nonphysical, "key 'gamma': the adiabatic index must be finite and > 1");
  }
  if (!std::isfinite(info.mu0_H_m) || !(info.mu0_H_m > 0.0)) {
    return Bare(Code::nonphysical, "key 'mu0_H_m': the permeability must be finite and > 0");
  }
  if (!std::isfinite(info.coverage_begin_s) || !std::isfinite(info.coverage_end_s)) {
    return Bare(Code::corrupt, "coverage bounds must be finite");
  }
  // One cut covers a single instant; several cuts cover a nonempty interval.
  if (info.cuts == 1 ? info.coverage_begin_s != info.coverage_end_s
                     : !(info.coverage_begin_s < info.coverage_end_s)) {
    return Bare(Code::corrupt, "coverage bounds are inconsistent with the number of cuts");
  }
  // C1: "Require Q^T Q = I and det Q = +1 within 1e-12."
  for (double q : info.triad) {
    if (!std::isfinite(q)) return Bare(Code::corrupt, "key 'triad': non-finite component");
  }
  for (int a = 0; a < 3; ++a) {
    for (int b = 0; b < 3; ++b) {
      double dot = 0.0;
      for (int i = 0; i < 3; ++i) {
        dot += info.triad[static_cast<std::size_t>(3 * i + a)] *
               info.triad[static_cast<std::size_t>(3 * i + b)];
      }
      if (!(std::fabs(dot - (a == b ? 1.0 : 0.0)) <= kTriadTolerance)) {
        return Bare(Code::corrupt, "key 'triad': Q^T Q differs from the identity by more than 1e-12");
      }
    }
  }
  if (!(std::fabs(Determinant3(info.triad) - 1.0) <= kTriadTolerance)) {
    return Bare(Code::corrupt, "key 'triad': det Q differs from +1 by more than 1e-12");
  }
  return Status::Ok();
}

Result<Metadata> FormatSeriesRoot(const SeriesInfo& info) {
  const Status valid = ValidateSeriesInfo(info);
  if (!valid.ok()) return valid.error();
  Metadata m;
  Status s;
  // Each setter validates its own value; the first failure is returned.
  const auto check = [&s](const Status& next) {
    if (s.ok() && !next.ok()) s = next;
  };
  check(m.SetIdentifier("basis", info.basis));
  check(m.SetIdentifierList("capabilities", info.capabilities));
  check(m.SetIdentifier("clock", info.clock));
  check(m.SetIdentifier("code_revision", info.code_revision));
  check(m.SetDigest("code_tree_digest", info.code_tree_digest));
  check(m.Set("compiler", info.compiler));
  check(m.SetIdentifier("composition", info.composition));
  check(m.SetDigest("config_digest", info.config_digest));
  check(m.SetIdentifier("conversion", info.conversion));
  check(m.SetF64("coverage_begin_s", info.coverage_begin_s));
  check(m.SetF64("coverage_end_s", info.coverage_end_s));
  check(m.SetU64("cuts", info.cuts));
  check(m.SetU64List("dimensions", {info.nr, info.ntheta}));
  check(m.SetIdentifier("eos", info.eos));
  check(m.SetIdentifier("frame", info.frame));
  check(m.SetF64("gamma", info.gamma));
  check(m.SetIdentifier("geometry", info.geometry));
  check(m.SetIdentifier("handedness", info.handedness));
  check(m.SetDigest("index_digest", info.index_digest));
  check(m.SetF64("mu0_H_m", info.mu0_H_m));
  check(m.SetIdentifier("origin", info.origin));
  check(m.SetIdentifier("potential", info.potential));
  check(m.SetIdentifier("run_id", info.run_id));
  check(m.SetIdentifier("schema", info.schema));
  check(m.SetIdentifierList("tag_names", info.tag_names));
  check(m.SetF64List("triad", std::vector<double>(info.triad.begin(), info.triad.end())));
  check(m.SetIdentifier("units", info.units));
  if (!s.ok()) return s.error();
  return m;
}

Result<SeriesInfo> ParseSeriesRoot(const Metadata& root) {
  // The schema token is examined before the key set: a file of a later
  // schema revision may legitimately have other keys, and must be reported
  // as an unsupported version rather than as a damaged version-1 file.
  Result<std::string> schema = root.GetIdentifier("schema");
  if (!schema.ok()) return schema.error();
  if (schema.value() != kSeriesSchema) {
    return Bare(Code::unsupported, "key 'schema': " + Quote(schema.value()) +
                                       " is not the supported schema '" + kSeriesSchema + "'");
  }
  const Status keys = root.RequireExactKeys(SeriesRootKeys());
  if (!keys.ok()) return keys.error();

  SeriesInfo info;
  info.schema = schema.value();
#define AMHD_ARCHIVE_GET(member, getter, key)   \
  do {                                          \
    auto got = root.getter(key);                \
    if (!got.ok()) return got.error();          \
    info.member = got.value();                  \
  } while (0)
  AMHD_ARCHIVE_GET(basis, GetIdentifier, "basis");
  AMHD_ARCHIVE_GET(capabilities, GetIdentifierList, "capabilities");
  AMHD_ARCHIVE_GET(clock, GetIdentifier, "clock");
  AMHD_ARCHIVE_GET(code_revision, GetIdentifier, "code_revision");
  AMHD_ARCHIVE_GET(code_tree_digest, GetDigest, "code_tree_digest");
  AMHD_ARCHIVE_GET(compiler, GetText, "compiler");
  AMHD_ARCHIVE_GET(composition, GetIdentifier, "composition");
  AMHD_ARCHIVE_GET(config_digest, GetDigest, "config_digest");
  AMHD_ARCHIVE_GET(conversion, GetIdentifier, "conversion");
  AMHD_ARCHIVE_GET(coverage_begin_s, GetF64, "coverage_begin_s");
  AMHD_ARCHIVE_GET(coverage_end_s, GetF64, "coverage_end_s");
  AMHD_ARCHIVE_GET(cuts, GetU64, "cuts");
  AMHD_ARCHIVE_GET(eos, GetIdentifier, "eos");
  AMHD_ARCHIVE_GET(frame, GetIdentifier, "frame");
  AMHD_ARCHIVE_GET(gamma, GetF64, "gamma");
  AMHD_ARCHIVE_GET(geometry, GetIdentifier, "geometry");
  AMHD_ARCHIVE_GET(handedness, GetIdentifier, "handedness");
  AMHD_ARCHIVE_GET(index_digest, GetDigest, "index_digest");
  AMHD_ARCHIVE_GET(mu0_H_m, GetF64, "mu0_H_m");
  AMHD_ARCHIVE_GET(origin, GetIdentifier, "origin");
  AMHD_ARCHIVE_GET(potential, GetIdentifier, "potential");
  AMHD_ARCHIVE_GET(run_id, GetIdentifier, "run_id");
  AMHD_ARCHIVE_GET(tag_names, GetIdentifierList, "tag_names");
  AMHD_ARCHIVE_GET(units, GetIdentifier, "units");
#undef AMHD_ARCHIVE_GET
  Result<std::vector<std::uint64_t>> dimensions = root.GetU64List("dimensions", 2);
  if (!dimensions.ok()) return dimensions.error();
  info.nr = dimensions.value()[0];
  info.ntheta = dimensions.value()[1];
  Result<std::vector<double>> triad = root.GetF64List("triad", 9);
  if (!triad.ok()) return triad.error();
  for (std::size_t i = 0; i < 9; ++i) info.triad[i] = triad.value()[i];
  const Status valid = ValidateSeriesInfo(info);
  if (!valid.ok()) return valid.error();
  return info;
}

// ---------------------------------------------------------------------------
// amhd-series-1: cuts
// ---------------------------------------------------------------------------
const std::vector<std::string>& CutKeys() {
  // C2: "integer ordinal, monotone binary64 elapsed seconds ..., exact
  // physical origin identifier, accepted step count, generation, predecessor
  // cut digest, grid digest, scope and capability mask ... the final accepted
  // timestep and its CFL, minima, maximum div-B residual, solver fallbacks
  // and rejection counts."  Ascending bytewise order ('P' sorts before '_'
  // and '_' before lower case).
  static const std::vector<std::string> keys = {
      "accepted_steps", "capability_mask",    "cfl",           "dt_s",
      "elapsed_s",      "fallbacks_total",    "generation",    "grid_digest",
      "max_div_b_residual", "min_p_Pa",       "min_rho_kg_m3", "ordinal",
      "origin",         "predecessor_digest", "rejections_total", "scope"};
  return keys;
}

Status ValidateCutInfo(const CutInfo& cut, std::size_t capability_count) {
  if (cut.ordinal >= kMaxCuts) return Bare(Code::corrupt, "key 'ordinal': larger than the format limit");
  if (!std::isfinite(cut.elapsed_s)) return Bare(Code::corrupt, "key 'elapsed_s': not finite");
  if (!IsIdentifier(cut.origin)) return Bare(Code::corrupt, "key 'origin': not an identifier token");
  if (!IsIdentifier(cut.scope)) return Bare(Code::corrupt, "key 'scope': not an identifier token");
  if (!IsDigestHex(cut.predecessor_digest)) {
    return Bare(Code::corrupt, "key 'predecessor_digest': not 64 lowercase hex characters");
  }
  if (!IsDigestHex(cut.grid_digest)) {
    return Bare(Code::corrupt, "key 'grid_digest': not 64 lowercase hex characters");
  }
  // Bit i of the mask refers to capability i of the series list; a bit
  // without a name has no meaning and is refused.
  if (capability_count < 64 && (cut.capability_mask >> capability_count) != 0) {
    return Bare(Code::corrupt, "key 'capability_mask': a bit beyond the series capability list is set");
  }
  if (!std::isfinite(cut.dt_s) || cut.dt_s < 0.0) {
    return Bare(Code::nonphysical, "key 'dt_s': the timestep must be finite and >= 0");
  }
  if (!std::isfinite(cut.cfl) || cut.cfl < 0.0) {
    return Bare(Code::nonphysical, "key 'cfl': the CFL number must be finite and >= 0");
  }
  // §7 "Rejection is atomic": an accepted state has finite p and rho > 0.
  if (!std::isfinite(cut.min_rho_kg_m3) || !(cut.min_rho_kg_m3 > 0.0)) {
    return Bare(Code::nonphysical, "key 'min_rho_kg_m3': an accepted state has density > 0");
  }
  if (!std::isfinite(cut.min_p_Pa) || !(cut.min_p_Pa > 0.0)) {
    return Bare(Code::nonphysical, "key 'min_p_Pa': an accepted state has pressure > 0");
  }
  if (!std::isfinite(cut.max_div_b_residual) || cut.max_div_b_residual < 0.0) {
    return Bare(Code::nonphysical, "key 'max_div_b_residual': must be finite and >= 0");
  }
  return Status::Ok();
}

Result<Metadata> FormatCutMetadata(const CutInfo& cut, std::size_t capability_count) {
  const Status valid = ValidateCutInfo(cut, capability_count);
  if (!valid.ok()) return valid.error();
  Metadata m;
  Status s;
  const auto check = [&s](const Status& next) {
    if (s.ok() && !next.ok()) s = next;
  };
  check(m.SetU64("accepted_steps", cut.accepted_steps));
  check(m.SetU64("capability_mask", cut.capability_mask));
  check(m.SetF64("cfl", cut.cfl));
  check(m.SetF64("dt_s", cut.dt_s));
  check(m.SetF64("elapsed_s", cut.elapsed_s));
  check(m.SetU64("fallbacks_total", cut.fallbacks_total));
  check(m.SetU64("generation", cut.generation));
  check(m.SetDigest("grid_digest", cut.grid_digest));
  check(m.SetF64("max_div_b_residual", cut.max_div_b_residual));
  check(m.SetF64("min_p_Pa", cut.min_p_Pa));
  check(m.SetF64("min_rho_kg_m3", cut.min_rho_kg_m3));
  check(m.SetU64("ordinal", cut.ordinal));
  check(m.SetIdentifier("origin", cut.origin));
  check(m.SetDigest("predecessor_digest", cut.predecessor_digest));
  check(m.SetU64("rejections_total", cut.rejections_total));
  check(m.SetIdentifier("scope", cut.scope));
  if (!s.ok()) return s.error();
  return m;
}

Result<CutInfo> ParseCutMetadata(const Metadata& metadata, std::size_t capability_count) {
  const Status keys = metadata.RequireExactKeys(CutKeys());
  if (!keys.ok()) return keys.error();
  CutInfo cut;
#define AMHD_ARCHIVE_GET(member, getter, key)   \
  do {                                          \
    auto got = metadata.getter(key);            \
    if (!got.ok()) return got.error();          \
    cut.member = got.value();                   \
  } while (0)
  AMHD_ARCHIVE_GET(accepted_steps, GetU64, "accepted_steps");
  AMHD_ARCHIVE_GET(capability_mask, GetU64, "capability_mask");
  AMHD_ARCHIVE_GET(cfl, GetF64, "cfl");
  AMHD_ARCHIVE_GET(dt_s, GetF64, "dt_s");
  AMHD_ARCHIVE_GET(elapsed_s, GetF64, "elapsed_s");
  AMHD_ARCHIVE_GET(fallbacks_total, GetU64, "fallbacks_total");
  AMHD_ARCHIVE_GET(generation, GetU64, "generation");
  AMHD_ARCHIVE_GET(grid_digest, GetDigest, "grid_digest");
  AMHD_ARCHIVE_GET(max_div_b_residual, GetF64, "max_div_b_residual");
  AMHD_ARCHIVE_GET(min_p_Pa, GetF64, "min_p_Pa");
  AMHD_ARCHIVE_GET(min_rho_kg_m3, GetF64, "min_rho_kg_m3");
  AMHD_ARCHIVE_GET(ordinal, GetU64, "ordinal");
  AMHD_ARCHIVE_GET(origin, GetIdentifier, "origin");
  AMHD_ARCHIVE_GET(predecessor_digest, GetDigest, "predecessor_digest");
  AMHD_ARCHIVE_GET(rejections_total, GetU64, "rejections_total");
  AMHD_ARCHIVE_GET(scope, GetIdentifier, "scope");
#undef AMHD_ARCHIVE_GET
  const Status valid = ValidateCutInfo(cut, capability_count);
  if (!valid.ok()) return valid.error();
  return cut;
}

Status ValidateFirstCut(const CutInfo& first) {
  if (first.ordinal != 0) {
    return Bare(Code::generation_conflict, "the first cut has ordinal " + FormatU64(first.ordinal) +
                                               ", expected 0");
  }
  // C2: "Use a zero digest for the initial parent."
  if (first.predecessor_digest != kZeroDigest) {
    return Bare(Code::generation_conflict,
                "the first cut names a predecessor; the initial parent must be the zero digest");
  }
  return Status::Ok();
}

Status ValidateCutSuccession(const CutInfo& previous, const std::string& previous_digest,
                             const CutInfo& next) {
  const std::string who = "cut " + FormatU64(next.ordinal) + " after cut " +
                          FormatU64(previous.ordinal) + ": ";
  if (next.ordinal != previous.ordinal + 1) {
    return Bare(Code::generation_conflict, who + "ordinals are not consecutive");
  }
  // C2 digest chain: a cut names the digest of the cut it follows.
  if (next.predecessor_digest != previous_digest) {
    return Bare(Code::generation_conflict,
                who + "predecessor digest " + next.predecessor_digest +
                    " is not the digest of the preceding cut " + previous_digest);
  }
  // §14: "A ... mismatched grid ... cannot enter the next consumer."
  if (next.grid_digest != previous.grid_digest) {
    return Bare(Code::generation_conflict, who + "grid digest differs from the preceding cut");
  }
  if (next.origin != previous.origin) {
    return Bare(Code::generation_conflict, who + "physical origin differs from the preceding cut");
  }
  // C2: "monotone binary64 elapsed seconds".  Strict reading: strictly
  // increasing, because two cuts at one instant cannot both be the state.
  if (!(next.elapsed_s > previous.elapsed_s)) {
    return Bare(Code::generation_conflict, who + "elapsed time does not increase (stale epoch)");
  }
  // E4: "replay stale generation" and "Write diagnostics from a rejected
  // state -> Monotone accepted generation".  Time advances only through
  // accepted steps, so generation and accepted step count must both grow.
  if (!(next.generation > previous.generation)) {
    return Bare(Code::generation_conflict,
                who + "generation " + FormatU64(next.generation) + " does not exceed " +
                    FormatU64(previous.generation) + " (stale or rejected state)");
  }
  if (!(next.accepted_steps > previous.accepted_steps)) {
    return Bare(Code::generation_conflict, who + "accepted step count does not increase");
  }
  if (next.fallbacks_total < previous.fallbacks_total ||
      next.rejections_total < previous.rejections_total) {
    return Bare(Code::generation_conflict, who + "a cumulative fallback or rejection count decreases");
  }
  return Status::Ok();
}

std::string CutDirectory(std::uint64_t ordinal) {
  std::string digits = FormatU64(ordinal);
  if (digits.size() < 10) digits.insert(0, 10 - digits.size(), '0');
  return "epochs/" + digits;
}

std::string CutRecordPath(std::uint64_t ordinal, const std::string& file_name) {
  return CutDirectory(ordinal) + "/" + file_name;
}

// ---------------------------------------------------------------------------
// amhd-series-1: normative records
// ---------------------------------------------------------------------------
namespace {

RecordRule ArrayRule(const std::string& name, DType dtype, std::vector<std::uint64_t> shape,
                     const std::string& unit, bool required) {
  RecordRule rule;
  rule.file_name = name + ".bin";
  rule.kind = Kind::array;
  rule.dtype = dtype;
  rule.shape = std::move(shape);
  rule.unit = unit;
  rule.required = required;
  return rule;
}

RecordRule TextRule(const std::string& file_name, Kind kind) {
  RecordRule rule;
  rule.file_name = file_name;
  rule.kind = kind;
  rule.dtype = DType::utf8;
  rule.unit = "-";
  rule.required = true;
  return rule;
}

std::string DescribeRule(const RecordRule& rule) {
  return std::string(KindName(rule.kind)) + " " + DTypeName(rule.dtype) + " shape " +
         FormatShape(rule.shape) + " unit " + rule.unit;
}

// Compare one inventory row with its normative rule.
Status MatchRule(const IndexRow& row, const RecordRule& rule) {
  if (row.kind != rule.kind || row.dtype != rule.dtype || row.shape != rule.shape ||
      row.unit != rule.unit) {
    RecordRule found;
    found.kind = row.kind;
    found.dtype = row.dtype;
    found.shape = row.shape;
    found.unit = row.unit;
    return Bare(Code::corrupt, "record '" + row.path + "' is " + DescribeRule(found) +
                                   " but amhd-series-1 requires " + DescribeRule(rule));
  }
  return Status::Ok();
}

}  // namespace

std::vector<RecordRule> GridRecordRules(const SeriesInfo& info) {
  // C2: `grid/r_face_m`, `grid/theta_face_rad`, shapes Nr+1 and Ntheta+1.
  std::vector<RecordRule> rules;
  rules.push_back(ArrayRule("grid/r_face_m", DType::f64, {info.nr + 1}, "m", true));
  rules.push_back(ArrayRule("grid/theta_face_rad", DType::f64, {info.ntheta + 1}, "rad", true));
  return rules;
}

std::vector<RecordRule> CutRecordRules(const SeriesInfo& info) {
  const std::uint64_t nr = info.nr, nt = info.ntheta;
  const std::vector<std::uint64_t> cell = {nr, nt};
  std::vector<RecordRule> rules;
  rules.push_back(TextRule("epoch.txt", Kind::meta));
  // A2 / C2 sources of truth: "One file per field per cut, all binary64. ...
  // No ghost cells."
  rules.push_back(ArrayRule("mass", DType::f64, cell, "kg", true));
  rules.push_back(ArrayRule("pr", DType::f64, cell, "kg.m/s", true));
  rules.push_back(ArrayRule("ptheta", DType::f64, cell, "kg.m/s", true));
  rules.push_back(ArrayRule("lz", DType::f64, cell, "kg.m2/s", true));
  rules.push_back(ArrayRule("etot", DType::f64, cell, "J", true));
  rules.push_back(ArrayRule("flux_r", DType::f64, {nr + 1, nt}, "Wb", true));
  rules.push_back(ArrayRule("flux_theta", DType::f64, {nr, nt + 1}, "Wb", true));
  rules.push_back(ArrayRule("flux_phi", DType::f64, cell, "Wb", true));
  for (std::size_t q = 0; q < info.tag_names.size(); ++q) {
    rules.push_back(ArrayRule("tag_mass_" + FormatU64(q), DType::f64, cell, "kg", true));
  }
  // C2 derived caches ("Cache for inspection"): optional.
  rules.push_back(ArrayRule("rho", DType::f64, cell, "kg/m3", false));
  rules.push_back(ArrayRule("p", DType::f64, cell, "Pa", false));
  rules.push_back(ArrayRule("v", DType::f64, {nr, nt, 3}, "m/s", false));
  rules.push_back(ArrayRule("B", DType::f64, {nr, nt, 3}, "T", false));
  rules.push_back(ArrayRule("div_v", DType::f64, cell, "1/s", false));
  rules.push_back(ArrayRule("heat", DType::f64, cell, "W/m3", false));
  rules.push_back(ArrayRule("div_B", DType::f64, cell, "T/m", false));
  // C2: "`region,valid,flags` | Cell shape | `u8,u8,u32`".  Strict reading
  // (§14 lists validity masks in the contract of an accepted epoch): required.
  rules.push_back(ArrayRule("region", DType::u8, cell, "1", true));
  rules.push_back(ArrayRule("valid", DType::u8, cell, "1", true));
  rules.push_back(ArrayRule("flags", DType::u32, cell, "1", true));
  // §14 lists the ledger in the contract of an accepted epoch: required.
  rules.push_back(TextRule("ledger.tsv", Kind::table));
  return rules;
}

Result<SeriesLayout> ValidateSeriesInventory(const std::vector<IndexRow>& rows,
                                             const SeriesInfo& info) {
  SeriesLayout layout;
  if (info.cuts > rows.size()) {
    return Bare(Code::corrupt, "series.txt declares " + FormatU64(info.cuts) +
                                   " cuts but the inventory has only " + FormatU64(rows.size()) +
                                   " records");
  }
  const std::vector<RecordRule> grid_rules = GridRecordRules(info);
  const std::vector<RecordRule> cut_rules = CutRecordRules(info);
  std::map<std::string, std::size_t> cut_rule_of;
  for (std::size_t i = 0; i < cut_rules.size(); ++i) cut_rule_of[cut_rules[i].file_name] = i;

  bool have_config = false, have_r = false, have_theta = false;
  // Per cut: which rules were seen.
  std::vector<std::vector<bool>> seen(static_cast<std::size_t>(info.cuts),
                                      std::vector<bool>(cut_rules.size(), false));
  layout.cuts.resize(static_cast<std::size_t>(info.cuts));
  std::vector<bool> cut_started(static_cast<std::size_t>(info.cuts), false);

  for (std::size_t r = 0; r < rows.size(); ++r) {
    const IndexRow& row = rows[r];
    if (row.path == "config.txt") {
      if (row.kind != Kind::config) {
        return Bare(Code::corrupt, "record 'config.txt' must have kind config");
      }
      layout.config_row = r;
      have_config = true;
      continue;
    }
    if (row.path == grid_rules[0].file_name || row.path == grid_rules[1].file_name) {
      const bool is_r = row.path == grid_rules[0].file_name;
      const Status match = MatchRule(row, grid_rules[is_r ? 0 : 1]);
      if (!match.ok()) return match.error();
      (is_r ? layout.r_face_row : layout.theta_face_row) = r;
      (is_r ? have_r : have_theta) = true;
      continue;
    }
    if (row.path == "tracks/surfaces.tsv" || row.path == "tracks/limits.tsv") {
      // C2: optional track evidence; stored and hashed, content rules deferred.
      if (row.kind != Kind::table) {
        return Bare(Code::corrupt, "record '" + row.path + "' must have kind table");
      }
      layout.track_rows.push_back(r);
      continue;
    }
    if (StartsWith(row.path, "epochs/")) {
      // epochs/NNNNNNNNNN/<file>: exactly three components, ten digits.
      const std::vector<std::string> parts = Split(row.path, '/');
      bool ordinal_ok = parts.size() == 3 && parts[1].size() == 10;
      std::uint64_t ordinal = 0;
      if (ordinal_ok) {
        for (char c : parts[1]) {
          if (!IsDigit(c)) {
            ordinal_ok = false;
            break;
          }
          ordinal = ordinal * 10u + static_cast<std::uint64_t>(c - '0');
        }
      }
      if (!ordinal_ok) {
        return Bare(Code::corrupt, "record '" + row.path +
                                       "' is not of the form epochs/NNNNNNNNNN/<file>");
      }
      if (ordinal >= info.cuts) {
        return Bare(Code::corrupt, "record '" + row.path + "' belongs to cut " + FormatU64(ordinal) +
                                       " but series.txt declares " + FormatU64(info.cuts) + " cuts");
      }
      const auto rule_at = cut_rule_of.find(parts[2]);
      if (rule_at == cut_rule_of.end()) {
        return Bare(Code::corrupt, "record '" + row.path + "' is not defined by amhd-series-1");
      }
      const Status match = MatchRule(row, cut_rules[rule_at->second]);
      if (!match.ok()) return match.error();
      const std::size_t k = static_cast<std::size_t>(ordinal);
      seen[k][rule_at->second] = true;
      if (!cut_started[k]) {
        cut_started[k] = true;
        layout.cuts[k].first = r;
      }
      layout.cuts[k].count = r - layout.cuts[k].first + 1;  // rows of a cut are contiguous (sorted)
      if (parts[2] == "epoch.txt") layout.cuts[k].epoch_row = r;
      continue;
    }
    return Bare(Code::corrupt, "record '" + row.path + "' is not defined by amhd-series-1");
  }
  if (!have_config) return Bare(Code::corrupt, "required record 'config.txt' is missing");
  if (!have_r) {
    return Bare(Code::corrupt, "required record '" + grid_rules[0].file_name + "' is missing");
  }
  if (!have_theta) {
    return Bare(Code::corrupt, "required record '" + grid_rules[1].file_name + "' is missing");
  }
  for (std::size_t k = 0; k < layout.cuts.size(); ++k) {
    for (std::size_t i = 0; i < cut_rules.size(); ++i) {
      if (cut_rules[i].required && !seen[k][i]) {
        return Bare(Code::corrupt, "required record '" + CutRecordPath(k, cut_rules[i].file_name) +
                                       "' of cut " + FormatU64(k) + " is missing");
      }
    }
  }
  return layout;
}

Status ValidateSeriesArrayContent(const std::string& file_name, DType dtype, const void* values,
                                  std::uint64_t count) {
  const std::size_t n = static_cast<std::size_t>(count);
  if (dtype == DType::f64) {
    const std::int64_t bad = FirstNonFinite(static_cast<const double*>(values), n);
    if (bad >= 0) {
      Error e = Bare(Code::nonphysical, "record '" + file_name + "': non-finite value at element " +
                                            FormatU64(static_cast<std::uint64_t>(bad)));
      e.index = bad;
      return e;
    }
    return Status::Ok();
  }
  if (dtype == DType::u8 && (file_name == "region.bin" || file_name == "valid.bin")) {
    // C2: "Region codes 0 unknown, 1 smooth ambient, 2 compressed sheath,
    // 3 tagged ejecta, 4 transition, 5 unresolved.  Validity is zero or one."
    const unsigned char limit = file_name == "region.bin" ? 5 : 1;
    const unsigned char* bytes = static_cast<const unsigned char*>(values);
    for (std::size_t i = 0; i < n; ++i) {
      if (bytes[i] > limit) {
        Error e = Bare(Code::corrupt, "record '" + file_name + "': code " + FormatU64(bytes[i]) +
                                          " at element " + FormatU64(i) + " exceeds " +
                                          FormatU64(limit));
        e.index = static_cast<std::int64_t>(i);
        return e;
      }
    }
  }
  return Status::Ok();
}

Status ValidateGridCoordinates(const std::vector<double>& r_face_m,
                               const std::vector<double>& theta_face_rad) {
  if (r_face_m.size() < 2 || theta_face_rad.size() < 2) {
    return Bare(Code::corrupt, "a grid needs at least two faces in each direction");
  }
  // A2 item 1: "validate monotone positive radii"; C2: "Monotone SI face
  // coordinates".
  for (std::size_t i = 0; i < r_face_m.size(); ++i) {
    if (!std::isfinite(r_face_m[i]) || !(r_face_m[i] > 0.0)) {
      Error e = Bare(Code::nonphysical, "grid/r_face_m.bin: face " + FormatU64(i) +
                                            " is not a finite positive radius");
      e.index = static_cast<std::int64_t>(i);
      return e;
    }
    if (i > 0 && !(r_face_m[i] > r_face_m[i - 1])) {
      Error e = Bare(Code::nonphysical, "grid/r_face_m.bin: radii are not strictly increasing at face " +
                                            FormatU64(i));
      e.index = static_cast<std::int64_t>(i);
      return e;
    }
  }
  for (std::size_t j = 0; j < theta_face_rad.size(); ++j) {
    const double t = theta_face_rad[j];
    if (!std::isfinite(t) || t < 0.0 || t > kPi) {
      Error e = Bare(Code::nonphysical, "grid/theta_face_rad.bin: face " + FormatU64(j) +
                                            " is outside [0, pi]");
      e.index = static_cast<std::int64_t>(j);
      return e;
    }
    if (j > 0 && !(t > theta_face_rad[j - 1])) {
      Error e = Bare(Code::nonphysical,
                     "grid/theta_face_rad.bin: colatitudes are not strictly increasing at face " +
                         FormatU64(j));
      e.index = static_cast<std::int64_t>(j);
      return e;
    }
  }
  return Status::Ok();
}

}  // namespace AMPS::MHD::Archive
