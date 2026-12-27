// tests/support/json_lite.hpp
//
// A small reader of JSON text for tests that judge the report of a program
// of this library (amhd-inspect --report): objects, arrays, strings, numbers,
// true, false and null, into a plain tree.  Header only; no state.
//
// Scope: the reports are written by this library and hold ASCII text.  A
// string escape \uXXXX is kept as the six characters it is written with; the
// other escapes of JSON are decoded.  Numbers are read as binary64 with
// strtod in the C locale of the process (the tests do not change the
// locale).
//
// Failure behaviour: Parse returns false and names the byte offset of the
// first thing it could not read; nothing is guessed.  The lookups return a
// null pointer (or NaN, or "") when a member is absent or has another kind,
// so a test can require what it needs and report what is missing.
#pragma once

#include <cmath>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

namespace AMPS::MHD::TestSupport {

struct JsonValue {
  enum class Kind { null, boolean, number, string, array, object };
  Kind kind = Kind::null;
  bool boolean = false;
  double number = 0.0;
  std::string string;
  std::vector<JsonValue> array;
  std::map<std::string, JsonValue> object;

  // Member `key` of an object (null pointer when this is not an object or
  // has no such member).
  const JsonValue* Get(const std::string& key) const {
    if (kind != Kind::object) return nullptr;
    const auto it = object.find(key);
    return it == object.end() ? nullptr : &it->second;
  }
  // The number of member `key` (NaN when absent or not a number).
  double Number(const std::string& key) const {
    const JsonValue* v = Get(key);
    return v && v->kind == Kind::number ? v->number : std::nan("");
  }
  // The string of member `key` ("" when absent or not a string).
  std::string String(const std::string& key) const {
    const JsonValue* v = Get(key);
    return v && v->kind == Kind::string ? v->string : std::string();
  }
};

namespace json_detail {

struct Cursor {
  const std::string& text;
  std::size_t at = 0;
  std::string error;

  void SkipBlank() {
    while (at < text.size() && (text[at] == ' ' || text[at] == '\n' || text[at] == '\t' || text[at] == '\r')) ++at;
  }
  bool Fail(const std::string& what) {
    if (error.empty()) error = what + " at byte " + std::to_string(at);
    return false;
  }
  bool Literal(const char* word) {
    const std::string w(word);
    if (text.compare(at, w.size(), w) != 0) return Fail("unknown literal");
    at += w.size();
    return true;
  }
  bool String(std::string* out) {
    if (at >= text.size() || text[at] != '"') return Fail("expected a string");
    ++at;
    out->clear();
    while (at < text.size() && text[at] != '"') {
      char c = text[at++];
      if (c == '\\') {
        if (at >= text.size()) return Fail("unfinished escape");
        const char e = text[at++];
        switch (e) {
          case 'n': c = '\n'; break;
          case 't': c = '\t'; break;
          case 'r': c = '\r'; break;
          case 'b': c = '\b'; break;
          case 'f': c = '\f'; break;
          case 'u':
            *out += "\\u";  // kept as written (header)
            continue;
          default: c = e; break;  // quote, backslash, slash
        }
      }
      *out += c;
    }
    if (at >= text.size()) return Fail("unfinished string");
    ++at;
    return true;
  }
  bool Value(JsonValue* out, int depth) {
    if (depth > 64) return Fail("nesting deeper than 64");
    SkipBlank();
    if (at >= text.size()) return Fail("unexpected end");
    const char c = text[at];
    if (c == '{') {
      out->kind = JsonValue::Kind::object;
      ++at;
      SkipBlank();
      if (at < text.size() && text[at] == '}') {
        ++at;
        return true;
      }
      for (;;) {
        SkipBlank();
        std::string key;
        if (!String(&key)) return false;
        SkipBlank();
        if (at >= text.size() || text[at] != ':') return Fail("expected ':'");
        ++at;
        if (!Value(&out->object[key], depth + 1)) return false;
        SkipBlank();
        if (at < text.size() && text[at] == ',') {
          ++at;
          continue;
        }
        if (at < text.size() && text[at] == '}') {
          ++at;
          return true;
        }
        return Fail("expected ',' or '}'");
      }
    }
    if (c == '[') {
      out->kind = JsonValue::Kind::array;
      ++at;
      SkipBlank();
      if (at < text.size() && text[at] == ']') {
        ++at;
        return true;
      }
      for (;;) {
        out->array.emplace_back();
        if (!Value(&out->array.back(), depth + 1)) return false;
        SkipBlank();
        if (at < text.size() && text[at] == ',') {
          ++at;
          continue;
        }
        if (at < text.size() && text[at] == ']') {
          ++at;
          return true;
        }
        return Fail("expected ',' or ']'");
      }
    }
    if (c == '"') {
      out->kind = JsonValue::Kind::string;
      return String(&out->string);
    }
    if (c == 't') {
      out->kind = JsonValue::Kind::boolean;
      out->boolean = true;
      return Literal("true");
    }
    if (c == 'f') {
      out->kind = JsonValue::Kind::boolean;
      out->boolean = false;
      return Literal("false");
    }
    if (c == 'n') {
      out->kind = JsonValue::Kind::null;
      return Literal("null");
    }
    // A number.
    const char* begin = text.c_str() + at;
    char* end = nullptr;
    const double value = std::strtod(begin, &end);
    if (end == begin) return Fail("expected a value");
    out->kind = JsonValue::Kind::number;
    out->number = value;
    at += static_cast<std::size_t>(end - begin);
    return true;
  }
};

}  // namespace json_detail

// Parses the whole of `text` into `out`.  False, with `error` set, when the
// text is not one JSON value followed by blanks only.
inline bool ParseJson(const std::string& text, JsonValue* out, std::string* error) {
  json_detail::Cursor cursor{text, 0, std::string()};
  *out = JsonValue();
  bool ok = cursor.Value(out, 0);
  if (ok) {
    cursor.SkipBlank();
    if (cursor.at != text.size()) ok = cursor.Fail("text after the value");
  }
  if (!ok && error) *error = cursor.error;
  return ok;
}

}  // namespace AMPS::MHD::TestSupport
