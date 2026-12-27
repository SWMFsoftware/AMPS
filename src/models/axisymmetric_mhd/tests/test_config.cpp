// tests/test_config.cpp -- verification of the strict configuration parser
// (amps_mhd/config.hpp, proposal Appendix B1) and of the SHA-256 used for its
// digests (amps_mhd/sha256.hpp, FIPS 180-4).
//
// Oracles (all independent of the code under test)
//   * SHA-256: FIPS 180-4 / NIST CSRC example vectors ("abc", empty, 448-bit,
//     896-bit, one million 'a') and digests of padding-boundary messages and
//     of a message with an embedded NUL produced by GNU coreutils sha256sum.
//   * Reals: the C++ compiler's own conversion of the same decimal literal
//     (correctly rounded per IEEE 754 / [lex.fcon]) and C printf("%.17g")
//     renderings recorded below as literals.
//   * Canonical text: written out by hand from the schema and deck; its
//     digest was produced by coreutils sha256sum from that literal text.
//
// Every check prints one line
//   PASS|FAIL|SKIP <name> | <measured> | <expected/threshold>
// and the program returns nonzero if any check FAILs.  SKIP is used only
// for the optional C-locale probe when the host has no comma-decimal locale.
#include <clocale>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <locale>
#include <string>
#include <vector>

#include "amps_mhd/config.hpp"
#include "amps_mhd/sha256.hpp"

using namespace AMPS::MHD;

namespace {

int g_pass = 0, g_fail = 0, g_skip = 0;

void Report(const std::string& name, bool ok, const std::string& measured,
            const std::string& expected) {
  std::printf("%s %s | measured: %s | expected: %s\n", ok ? "PASS" : "FAIL", name.c_str(),
              measured.c_str(), expected.c_str());
  ++(ok ? g_pass : g_fail);
}

void Skip(const std::string& name, const std::string& reason) {
  std::printf("SKIP %s | %s\n", name.c_str(), reason.c_str());
  ++g_skip;
}

std::string Hex(double x) {
  std::uint64_t bits = 0;
  std::memcpy(&bits, &x, sizeof bits);
  char buf[32];
  std::snprintf(buf, sizeof buf, "0x%016llx", static_cast<unsigned long long>(bits));
  return buf;
}

bool SameBits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

// Printable form of a test input for the log (non-printable bytes escaped).
std::string Show(const std::string& s) {
  std::string out;
  for (unsigned char c : s) {
    if (c >= 0x20 && c < 0x7f) {
      out.push_back(static_cast<char>(c));
    } else {
      char buf[8];
      std::snprintf(buf, sizeof buf, "\\x%02X", c);
      out += buf;
    }
  }
  return out;
}

// The error detail must name the line as "line N," or "line N:" (N > 0), or
// "(no line)" for N == 0, and the key as 'key' when one is given.
bool NamesLine(const std::string& detail, std::size_t line) {
  if (line == 0) return detail.find("(no line)") != std::string::npos;
  const std::string tag = "line " + std::to_string(line);
  for (std::size_t at = detail.find(tag); at != std::string::npos; at = detail.find(tag, at + 1)) {
    const std::size_t next = at + tag.size();
    if (next < detail.size() && (detail[next] == ',' || detail[next] == ':')) return true;
  }
  return false;
}

// Expect ParseConfig to fail with Code::invalid_input, naming `line` and
// `key` (if non-empty) and containing `reason` (if non-empty).
void ExpectReject(const std::string& name, const ConfigSchema& schema, const std::string& input,
                  std::size_t line, const std::string& key, const std::string& reason) {
  const auto r = ParseConfig(input, schema);
  if (r.ok()) {
    Report(name, false, "accepted input \"" + Show(input) + "\"", "rejection");
    return;
  }
  const Error& e = r.error();
  bool ok = e.code == Code::invalid_input && NamesLine(e.detail, line);
  if (!key.empty()) ok = ok && e.detail.find("'" + key + "'") != std::string::npos;
  if (!reason.empty()) ok = ok && e.detail.find(reason) != std::string::npos;
  std::string expect = "invalid_input naming " +
                       (line ? "line " + std::to_string(line) : std::string("(no line)"));
  if (!key.empty()) expect += ", key '" + key + "'";
  if (!reason.empty()) expect += ", reason containing \"" + reason + "\"";
  Report(name, ok, std::string(CodeName(e.code)) + ": " + e.detail, expect);
}

void ExpectSchemaReject(const std::string& name, const Status& s, const ConfigSchema& schema,
                        const std::string& key) {
  const bool unchanged = key.empty() || schema.Find(key) == nullptr;
  const bool ok = !s.ok() && s.error().code == Code::invalid_input && unchanged;
  Report(name, ok,
         s.ok() ? std::string("accepted")
                : std::string(CodeName(s.error().code)) + ": " + s.error().detail +
                      (unchanged ? " (schema unchanged)" : " (SCHEMA MODIFIED)"),
         "invalid_input at schema construction, schema unchanged");
}

// ---------------------------------------------------------------------------
// Schemas used by the tests
// ---------------------------------------------------------------------------
constexpr double kPiLiteral = 3.141592653589793;  // binary64 nearest to pi

// B1-like schema covering every type, units with upper-case SI symbols,
// required and optional keys.
bool BuildMainSchema(ConfigSchema& s, std::string* failure) {
  const Status st[] = {
      s.AddString("schema"),
      s.AddEnumeration("problem", {"solar-cap-1", "magnetic-ring-1"}),
      s.AddReal("gamma", "", RealRange::Make(1.0, false, std::numeric_limits<double>::infinity(), true)),
      s.AddReal("r_min_m", "_m", RealRange::Positive()),
      s.AddReal("rho0_kg_m3", "_kg_m3", RealRange::Positive(), 1e-14),
      s.AddReal("b0_T", "_T", RealRange::Any(), 0.0),
      s.AddReal("p0_Pa", "_Pa", RealRange::Positive(), 1e-5),
      s.AddReal("theta_max_rad", "_rad", RealRange::Closed(0.0, kPiLiteral), 1.5707963267948966),
      s.AddReal("cfl", "", RealRange::Make(0.0, false, 1.0, true), 0.35),
      s.AddReal("stop_s", "_s", RealRange::NonNegative(), 10800.0),
      s.AddCount("nr", "", CountRange{1, 1000000}),
      s.AddCount("max_halvings", "", CountRange{0, 8}, std::uint64_t{8}),
      s.AddInteger("offset", "", IntegerRange{-100, 100}, std::int64_t{0}),
      s.AddBoolean("compare_columns", false),
      s.AddEnumeration("solver", {"hll", "hlld"}, std::string("hlld")),
      s.AddString("label", std::string("unlabeled")),
  };
  for (const Status& x : st) {
    if (!x.ok()) {
      *failure = x.error().Describe();
      return false;
    }
  }
  return true;
}

// The deck exercises CRLF, surrounding whitespace, blank and whitespace-only
// lines, comments with multi-byte UTF-8 (2-, 3- and 4-byte sequences) and a
// final line without LF.  Line numbers matter for SourceLine checks:
//   1 comment, 2 schema (CRLF), 3 problem, 4 gamma, 5 r_min_m, 6 blank(tab),
//   7 nr, 8 comment (UTF-8), 9 b0_T, 10 solver, 11 compare_columns,
//   12 offset, 13 label, 14 cfl (no final LF).
const std::string kDeck =
    "# AMPS MHD controlled input (test deck)\n"
    "  schema = amhd-run-1  \r\n"
    "problem=solar-cap-1\n"
    "gamma=1.6666666666666667\n"
    "\tr_min_m\t=\t1739250000\n"
    "\t\n"
    "nr=256\n"
    "   # \xC2\xB5" "0 = 4\xCF\x80\xC3\x97" "1e-7 \xE2\x80\x94 \xF0\x9D\x84\x9E ok\n"
    "b0_T=-2.5e-9\n"
    "solver=hll\n"
    "compare_columns=true\n"
    "offset=-7\n"
    "label=run/2026-12-18:a\n"
    "cfl=1";

// Hand-written canonical resolution of kDeck (reals as C printf "%.17g").
const std::string kDeckCanonical =
    "b0_T=-2.5000000000000001e-09\n"
    "cfl=1\n"
    "compare_columns=true\n"
    "gamma=1.6666666666666667\n"
    "label=run/2026-12-18:a\n"
    "max_halvings=8\n"
    "nr=256\n"
    "offset=-7\n"
    "p0_Pa=1.0000000000000001e-05\n"
    "problem=solar-cap-1\n"
    "r_min_m=1739250000\n"
    "rho0_kg_m3=1e-14\n"
    "schema=amhd-run-1\n"
    "solver=hll\n"
    "stop_s=10800\n"
    "theta_max_rad=1.5707963267948966\n";

// coreutils: printf '%s' "<kDeckCanonical>" | sha256sum
const char* const kDeckCanonicalSha256 =
    "0b07ed2425bac477cad4499b073287df280daa5cc198c596932093565835e907";

// Same configuration, different spelling: other order, comments, explicit
// defaults, equivalent numeric spellings that round to the same binary64.
const std::string kDeckEquivalent =
    "cfl=1.0\n"
    "label=run/2026-12-18:a\n"
    "# reordered and respelled\n"
    "offset=-7\n"
    "compare_columns=true\n"
    "solver=hll\n"
    "b0_T=-25e-10\n"
    "nr=256\n"
    "max_halvings=8\n"
    "r_min_m=1.73925e9\n"
    "gamma=1.66666666666666674\n"
    "rho0_kg_m3=1.0e-14\n"
    "problem=solar-cap-1\n"
    "schema=amhd-run-1\n";

// Minimal one-key schemas for grammar tests (no range interference).
ConfigSchema OneKey(ConfigType t) {
  ConfigSchema s;
  switch (t) {
    case ConfigType::real: (void)s.AddReal("x", "", RealRange::Any()); break;
    case ConfigType::count: (void)s.AddCount("n", "", CountRange{}); break;
    case ConfigType::integer: (void)s.AddInteger("k", "", IntegerRange{}); break;
    case ConfigType::boolean: (void)s.AddBoolean("flag"); break;
    case ConfigType::enumeration: (void)s.AddEnumeration("mode", {"hll", "hlld"}); break;
    case ConfigType::string: (void)s.AddString("label"); break;
  }
  return s;
}

// ---------------------------------------------------------------------------
// SHA-256 checks
// ---------------------------------------------------------------------------
void CheckSha(const std::string& name, const std::string& message, const std::string& expected) {
  const std::string got = Sha256Hex(message);
  Report(name, got == expected, got, expected);
}

void Sha256Tests() {
  // FIPS 180-4 examples (NIST CSRC "SHA256.pdf" / "SHA2_Additional.pdf").
  CheckSha("sha256.fips_abc", "abc",
           "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
  CheckSha("sha256.fips_empty", "",
           "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
  CheckSha("sha256.fips_448bit", "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq",
           "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
  CheckSha("sha256.fips_896bit",
           "abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmnhijklmnoijklmnopjklmnopqklmnopqr"
           "lmnopqrsmnopqrstnopqrstu",
           "cf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1");
  CheckSha("sha256.fips_million_a", std::string(1000000, 'a'),
           "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");

  // Padding boundaries (55: length fits in the same block, 56: forces an
  // extra block, 63/64/65 around one block, 119..128 around two blocks).
  // Oracle: head -c N /dev/zero | tr '\0' a | sha256sum
  const struct {
    int n;
    const char* hex;
  } kBoundary[] = {
      {1, "ca978112ca1bbdcafac231b39a23dc4da786eff8147c4e72b9807785afee48bb"},
      {55, "9f4390f8d30c2dd92ec9f095b65e2b9ae9b0a925a5258e241c9f1e910f734318"},
      {56, "b35439a4ac6f0948b6d6f9e3c6af0f5f590ce20f1bde7090ef7970686ec6738a"},
      {63, "7d3e74a05d7db15bce4ad9ec0658ea98e3f06eeecf16b4c6fff2da457ddc2f34"},
      {64, "ffe054fe7ae0cb6dc65c3af9b61d5209f439851db43d0ba5997337df154668eb"},
      {65, "635361c48bb9eab14198e76ea8ab7f1a41685d6ad62aa9146d301d4f17eb0ae0"},
      {119, "31eba51c313a5c08226adf18d4a359cfdfd8d2e816b13f4af952f7ea6584dcfb"},
      {120, "2f3d335432c70b580af0e8e1b3674a7c020d683aa5f73aaaedfdc55af904c21c"},
      {127, "c57e9278af78fa3cab38667bef4ce29d783787a2f731d4e12200270f0c32320a"},
      {128, "6836cf13bac400e9105071cd6af47084dfacad4e5e302c94bfed24e013afb73e"},
      {1000, "41edece42d63e8d9bf515a9ba6932e1c20cbc9f5a5d134645adb5db1b9737ea3"},
  };
  for (const auto& b : kBoundary)
    CheckSha("sha256.boundary_" + std::to_string(b.n) + "_a", std::string(b.n, 'a'), b.hex);

  // Embedded NUL is hashed as data (printf 'a\0b' | sha256sum).
  CheckSha("sha256.embedded_nul", std::string("a\0b", 3),
           "59b271ae1bbcb1d31d41929817f4b16fb439eb4f31520b5ad1d5ce98920a7138");

  // Incremental hashing: every two-part split and byte-by-byte feeding of a
  // 200-byte message containing all byte values must equal the one-shot
  // digest; Finish() must reset the object so it can be reused.
  std::string msg;
  for (int i = 0; i < 200; ++i) msg.push_back(static_cast<char>((i * 37 + 11) & 0xff));
  const std::string one_shot = Sha256Hex(msg);
  int mismatches = 0;
  Sha256 h;
  for (std::size_t cut = 0; cut <= msg.size(); ++cut) {
    h.Update(msg.data(), cut);
    h.Update(msg.data() + cut, msg.size() - cut);
    if (DigestHex(h.Finish()) != one_shot) ++mismatches;
  }
  for (char c : msg) h.Update(&c, 1);
  if (DigestHex(h.Finish()) != one_shot) ++mismatches;
  h.Update(nullptr, 0);  // allowed: empty update with null pointer
  if (DigestHex(h.Finish()) != "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855")
    ++mismatches;
  Report("sha256.incremental_splits_and_reset", mismatches == 0,
         std::to_string(mismatches) + " mismatching digests over 203 incremental runs", "0");
}

// ---------------------------------------------------------------------------
// Positive parser checks
// ---------------------------------------------------------------------------
void PositiveTests(const ConfigSchema& schema) {
  const auto r = ParseConfig(kDeck, schema);
  Report("config.parse_full_deck", r.ok(), r.ok() ? "ok" : r.error().Describe(), "ok");
  if (!r.ok()) return;
  const ParsedConfig& c = r.value();

  // Typed values, bitwise against the compiler's conversion of the literals.
  {
    std::string bad;
    auto real_is = [&](const char* k, double want) {
      const auto v = c.GetReal(k);
      if (!v.ok() || !SameBits(v.value(), want))
        bad += std::string(k) + "=" + (v.ok() ? Hex(v.value()) : v.error().detail) + " ";
    };
    real_is("gamma", 5.0 / 3.0);
    real_is("r_min_m", 1739250000.0);
    real_is("b0_T", -2.5e-9);
    real_is("cfl", 1.0);
    real_is("rho0_kg_m3", 1e-14);           // default
    real_is("p0_Pa", 1e-5);                 // default
    real_is("theta_max_rad", 1.5707963267948966);
    real_is("stop_s", 10800.0);
    const auto nr = c.GetCount("nr");
    if (!nr.ok() || nr.value() != 256u) bad += "nr ";
    const auto mh = c.GetCount("max_halvings");
    if (!mh.ok() || mh.value() != 8u) bad += "max_halvings ";
    const auto off = c.GetInteger("offset");
    if (!off.ok() || off.value() != -7) bad += "offset ";
    const auto cc = c.GetBoolean("compare_columns");
    if (!cc.ok() || cc.value() != true) bad += "compare_columns ";
    const auto sv = c.GetEnumeration("solver");
    if (!sv.ok() || sv.value() != "hll") bad += "solver ";
    const auto pr = c.GetEnumeration("problem");
    if (!pr.ok() || pr.value() != "solar-cap-1") bad += "problem ";
    const auto sc = c.GetString("schema");
    if (!sc.ok() || sc.value() != "amhd-run-1") bad += "schema ";
    const auto lb = c.GetString("label");
    if (!lb.ok() || lb.value() != "run/2026-12-18:a") bad += "label ";
    Report("config.typed_values_bitwise", bad.empty(), bad.empty() ? "all 16 keys exact" : bad,
           "every value equal to the literal (bitwise for reals)");
  }

  // Source lines (explicit) and defaults (line 0).
  {
    const auto g = c.SourceLine("gamma"), s = c.SourceLine("schema"), cf = c.SourceLine("cfl"),
               d = c.SourceLine("rho0_kg_m3"), u = c.SourceLine("no_such_key");
    const bool ok = g.ok() && g.value() == 4 && s.ok() && s.value() == 2 && cf.ok() &&
                    cf.value() == 14 && d.ok() && d.value() == 0 && !u.ok() &&
                    u.error().code == Code::invalid_input;
    Report("config.source_lines_and_defaults", ok,
           "gamma=" + (g.ok() ? std::to_string(g.value()) : "err") +
               " schema=" + (s.ok() ? std::to_string(s.value()) : "err") +
               " cfl=" + (cf.ok() ? std::to_string(cf.value()) : "err") +
               " rho0_kg_m3=" + (d.ok() ? std::to_string(d.value()) : "err") +
               " unknown=" + (u.ok() ? "accepted" : CodeName(u.error().code)),
           "gamma=4 schema=2 cfl=14 rho0_kg_m3=0 unknown=invalid_input");
  }

  Report("config.input_bytes_verbatim", c.input_bytes() == kDeck,
         std::to_string(c.input_bytes().size()) + " bytes",
         std::to_string(kDeck.size()) + " identical bytes");
  Report("config.input_sha256", c.input_sha256() == Sha256Hex(kDeck), c.input_sha256(),
         "SHA-256 of the raw input bytes");
  Report("config.canonical_text", c.canonical_text() == kDeckCanonical,
         "\n" + c.canonical_text(), "\n" + kDeckCanonical);
  Report("config.canonical_sha256_coreutils", c.canonical_sha256() == kDeckCanonicalSha256,
         c.canonical_sha256(), kDeckCanonicalSha256);

  // Equivalent spelling -> identical canonical text and digest, different
  // input bytes and input digest.
  const auto r2 = ParseConfig(kDeckEquivalent, schema);
  if (!r2.ok()) {
    Report("config.canonical_invariance", false, r2.error().Describe(), "ok");
  } else {
    const ParsedConfig& c2 = r2.value();
    const bool ok = c2.canonical_text() == c.canonical_text() &&
                    c2.canonical_sha256() == c.canonical_sha256() &&
                    c2.input_bytes() == kDeckEquivalent && c2.input_sha256() != c.input_sha256();
    Report("config.canonical_invariance", ok,
           "canonical " + c2.canonical_sha256() + ", input " + c2.input_sha256(),
           "canonical " + c.canonical_sha256() + ", input digest different");
  }

  // Wrong-type and unknown-key access are errors, never defaults.
  {
    const auto a = c.GetCount("gamma");
    const auto b = c.GetReal("nr");
    const auto d = c.GetString("solver");  // enumeration, not string
    const auto e = c.GetReal("missing_key");
    const bool ok = !a.ok() && a.error().code == Code::invalid_input && !b.ok() &&
                    b.error().code == Code::invalid_input && !d.ok() &&
                    d.error().code == Code::invalid_input && !e.ok() &&
                    e.error().code == Code::invalid_input;
    Report("config.wrong_type_access_rejected", ok,
           std::string(a.ok() ? "GetCount(gamma) accepted" : a.error().detail) + " / " +
               (d.ok() ? "GetString(solver) accepted" : d.error().detail),
           "invalid_input for every wrong-type or undeclared access");
  }
}

void RealFormTests() {
  const ConfigSchema s = OneKey(ConfigType::real);
  // Accepted spellings; expected value = the compiler's conversion of the
  // same literal; expected canonical = C printf("%.17g") (recorded).
  const struct {
    const char* text;
    double value;
    const char* canonical;
  } kAccept[] = {
      {"1", 1.0, "1"},
      {"-2.5", -2.5, "-2.5"},
      {"1e-17", 1e-17, "1.0000000000000001e-17"},
      {"1.6666666666666667", 1.6666666666666667, "1.6666666666666667"},
      {"1E+5", 1E+5, "100000"},
      {"0", 0.0, "0"},
      {"-0", 0.0, "0"},
      {"-0.0e7", 0.0, "0"},
      {"0.000e-500", 0.0, "0"},
      {"0.1", 0.1, "0.10000000000000001"},
      {"1e20", 1e20, "1e+20"},
      {"123456789012345678901234567890", 123456789012345678901234567890.0,
       "1.2345678901234568e+29"},
      {"2.2250738585072014e-308", 2.2250738585072014e-308, "2.2250738585072014e-308"},
      {"1.7976931348623157e308", 1.7976931348623157e308, "1.7976931348623157e+308"},
  };
  for (const auto& a : kAccept) {
    const auto r = ParseConfig(std::string("x=") + a.text + "\n", s);
    const std::string name = std::string("config.real_accept[") + a.text + "]";
    if (!r.ok()) {
      Report(name, false, r.error().detail, std::string("accepted as ") + a.canonical);
      continue;
    }
    const double v = r.value().GetReal("x").value();
    const std::string canon = r.value().canonical_text();
    const bool ok = SameBits(v, a.value) && !std::signbit(v) == !std::signbit(a.value) &&
                    canon == std::string("x=") + a.canonical + "\n";
    Report(name, ok, Hex(v) + " canonical '" + Show(canon) + "'",
           Hex(a.value) + " canonical 'x=" + a.canonical + "\\x0A'");
  }

  // Locale independence (C++ global locale): a numpunct with ',' decimal
  // point and '.' grouping installed globally must not change parsing or
  // canonical printing.
  struct CommaPunct : std::numpunct<char> {
    char do_decimal_point() const override { return ','; }
    char do_thousands_sep() const override { return '.'; }
    std::string do_grouping() const override { return "\3"; }
  };
  const std::locale saved = std::locale::global(std::locale(std::locale::classic(), new CommaPunct));
  {
    const auto r = ParseConfig("x=1234567.25\n", s);
    const bool ok = r.ok() && SameBits(r.value().GetReal("x").value(), 1234567.25) &&
                    r.value().canonical_text() == "x=1234567.25\n";
    const auto bad = ParseConfig("x=1,5\n", s);
    Report("config.locale_cpp_global_comma", ok && !bad.ok(),
           r.ok() ? "'" + Show(r.value().canonical_text()) + "', '1,5' " +
                        (bad.ok() ? "accepted" : "rejected")
                  : r.error().detail,
           "'x=1234567.25\\x0A', '1,5' rejected");
  }
  std::locale::global(saved);

  // Locale independence (C locale, affects strtod/printf): use a host locale
  // whose LC_NUMERIC decimal point is ','; SKIP if none is installed.
  const char* kCommaLocales[] = {"en_DK.utf8", "en_DK.UTF-8", "de_DE.UTF-8", "de_DE.utf8",
                                 "fr_FR.UTF-8", "fr_FR.utf8", "nl_NL.UTF-8", "ru_RU.UTF-8"};
  const std::string saved_c = std::setlocale(LC_ALL, nullptr);
  const char* used = nullptr;
  for (const char* name : kCommaLocales) {
    if (std::setlocale(LC_ALL, name) && std::localeconv()->decimal_point[0] == ',') {
      used = name;
      break;
    }
  }
  if (!used) {
    std::setlocale(LC_ALL, saved_c.c_str());
    Skip("config.locale_c_comma", "no installed C locale with ',' decimal point");
  } else {
    const auto r = ParseConfig("x=0.1\n", s);
    const auto bad = ParseConfig("x=0,1\n", s);
    std::setlocale(LC_ALL, saved_c.c_str());
    const bool ok = r.ok() && SameBits(r.value().GetReal("x").value(), 0.1) &&
                    r.value().canonical_text() == "x=0.10000000000000001\n" && !bad.ok();
    Report(std::string("config.locale_c_comma[") + used + "]", ok,
           r.ok() ? "'" + Show(r.value().canonical_text()) + "', '0,1' " +
                        (bad.ok() ? "accepted" : "rejected")
                  : r.error().detail,
           "'x=0.10000000000000001\\x0A', '0,1' rejected");
  }

  // Rejected real spellings.
  const struct {
    const char* text;
    const char* reason;
  } kReject[] = {
      {"nan", "not a decimal real"},      {"NaN", "not a decimal real"},
      {"-nan", "not a decimal real"},     {"inf", "not a decimal real"},
      {"-inf", "not a decimal real"},     {"Infinity", "not a decimal real"},
      {"infinity", "not a decimal real"}, {"0x1p3", "trailing"},
      {"0x10", "trailing"},               {"1,5", "trailing"},
      {"1.5x", "trailing"},               {"1e", "exponent without digits"},
      {"1e+", "exponent without digits"}, {"1e-", "exponent without digits"},
      {".5", "not a decimal real"},       {"1.", "followed by a digit"},
      {"+1", "not a decimal real"},       {"01", "leading zero"},
      {"-01", "leading zero"},            {"00", "leading zero"},
      {"--1", "not a decimal real"},      {"1..2", "followed by a digit"},
      {"1.5.1", "trailing"},              {"1e5.5", "trailing"},
      {"1_000", "trailing"},              {"1d5", "trailing"},
      {"1e400", "overflows"},             {"-1e400", "overflows"},
      {"1e99999999999999999999", "overflows"},
      {"1e-400", "underflows to zero"},   {"-1e-99999999999999999999", "underflows to zero"},
      {"4e-320", "subnormal"},            {"2.2250738585072009e-308", "subnormal"},
  };
  for (const auto& rj : kReject)
    ExpectReject(std::string("config.real_reject[") + rj.text + "]", s,
                 std::string("x=") + rj.text + "\n", 1, "x", rj.reason);
  // Non-ASCII digit (ARABIC-INDIC DIGIT ONE, U+0661).
  ExpectReject("config.real_reject[non_ascii_digit]", s, "x=\xD9\xA1\n", 1, "x", "non-ASCII");
}

void IntegerFormTests() {
  const ConfigSchema sc = OneKey(ConfigType::count);
  const struct {
    const char* text;
    std::uint64_t value;
  } kCountOk[] = {{"0", 0u}, {"256", 256u}, {"18446744073709551615", 18446744073709551615u}};
  for (const auto& a : kCountOk) {
    const auto r = ParseConfig(std::string("n=") + a.text, sc);
    const bool ok = r.ok() && r.value().GetCount("n").value() == a.value &&
                    r.value().canonical_text() == std::string("n=") + a.text + "\n";
    Report(std::string("config.count_accept[") + a.text + "]", ok,
           r.ok() ? Show(r.value().canonical_text()) : r.error().detail, a.text);
  }
  const char* kCountBad[] = {"1.0", "1e3", "+5",   "-5", "-0", "05", "00", "18446744073709551616",
                             "99999999999999999999", "5x", "0x10", "1,000", "\xD9\xA1"};
  for (const char* t : kCountBad)
    ExpectReject(std::string("config.count_reject[") + Show(t) + "]", sc,
                 std::string("n=") + t + "\n", 1, "n", "");

  const ConfigSchema si = OneKey(ConfigType::integer);
  const struct {
    const char* text;
    std::int64_t value;
    const char* canonical;
  } kIntOk[] = {{"0", 0, "0"},
                {"-5", -5, "-5"},
                {"-0", 0, "0"},
                {"9223372036854775807", std::numeric_limits<std::int64_t>::max(),
                 "9223372036854775807"},
                {"-9223372036854775808", std::numeric_limits<std::int64_t>::min(),
                 "-9223372036854775808"}};
  for (const auto& a : kIntOk) {
    const auto r = ParseConfig(std::string("k=") + a.text, si);
    const bool ok = r.ok() && r.value().GetInteger("k").value() == a.value &&
                    r.value().canonical_text() == std::string("k=") + a.canonical + "\n";
    Report(std::string("config.integer_accept[") + a.text + "]", ok,
           r.ok() ? Show(r.value().canonical_text()) : r.error().detail, a.canonical);
  }
  const char* kIntBad[] = {"+5",  "1.0", "1e2", "9223372036854775808", "-9223372036854775809",
                           "--5", "05",  "-05", "-",                   "5-",
                           "-+5"};
  for (const char* t : kIntBad)
    ExpectReject(std::string("config.integer_reject[") + t + "]", si,
                 std::string("k=") + t + "\n", 1, "k", "");
}

// ---------------------------------------------------------------------------
// Rejections of the line grammar and of semantic rules
// ---------------------------------------------------------------------------
void RejectionTests(const ConfigSchema& m) {
  // A valid prefix so that rejections are located on later lines.
  const std::string head = "schema=amhd-run-1\nproblem=solar-cap-1\n";  // lines 1-2
  const std::string tail = "gamma=1.5\nr_min_m=1\nnr=4\n";

  ExpectReject("config.reject.no_equals", m, head + "gamma 1.5\n" + tail, 3, "", "no '='");
  ExpectReject("config.reject.empty_key", m, head + "=5\n" + tail, 3, "", "empty key");
  ExpectReject("config.reject.empty_value", m, head + "gamma=\n" + tail, 3, "gamma", "empty value");
  ExpectReject("config.reject.empty_value_whitespace", m, head + "gamma= \t \n" + tail, 3, "gamma",
               "empty value");
  ExpectReject("config.reject.duplicate_key", m, head + tail + "nr=4\n", 6, "nr",
               "first assigned on line 5");
  ExpectReject("config.reject.duplicate_key_same_value_other_spelling", m,
               head + tail + "gamma=1.50\n", 6, "gamma", "duplicate");
  ExpectReject("config.reject.nul_in_value", m, head + std::string("nr=2\0" "56\n", 6) + tail, 3,
               "", "NUL");
  ExpectReject("config.reject.nul_in_comment", m, head + std::string("# a\0b\n", 6) + tail, 3, "",
               "NUL");
  ExpectReject("config.reject.nul_at_end", m, head + tail + std::string("\0", 1), 6, "", "NUL");

  const struct {
    const char* name;
    const char* bytes;
  } kBadUtf8[] = {
      {"lone_continuation_80", "# \x80\n"},
      {"overlong_C0_AF", "# \xC0\xAF\n"},
      {"overlong_C1_BF", "# \xC1\xBF\n"},
      {"overlong_E0_80_AF", "# \xE0\x80\xAF\n"},
      {"overlong_F0_80_80_AF", "# \xF0\x80\x80\xAF\n"},
      {"surrogate_ED_A0_80", "# \xED\xA0\x80\n"},
      {"above_10FFFF_F4_90_80_80", "# \xF4\x90\x80\x80\n"},
      {"lead_F5", "# \xF5\x80\x80\x80\n"},
      {"byte_FF", "# \xFF\n"},
      {"byte_FE", "# \xFE\n"},
      {"truncated_before_LF", "# \xE2\x82\n"},
      {"truncated_4byte", "# \xF0\x9D\x84\n"},
  };
  for (const auto& b : kBadUtf8)
    ExpectReject(std::string("config.reject.utf8_") + b.name, m, head + b.bytes + tail, 3, "",
                 "invalid UTF-8");
  ExpectReject("config.reject.utf8_truncated_at_eof", m, head + tail + "# \xE2\x82", 6, "",
               "invalid UTF-8");
  ExpectReject("config.reject.utf8_bom", m, "\xEF\xBB\xBF" + head + tail, 1, "", "byte-order mark");

  ExpectReject("config.reject.value_two_tokens", m, head + "nr=256 512\n" + tail, 3, "nr",
               "whitespace");
  ExpectReject("config.reject.value_tab_token", m, head + "nr=256\t512\n" + tail, 3, "nr",
               "whitespace");
  ExpectReject("config.reject.inline_comment", m, head + "nr=256 # cells\n" + tail, 3, "nr",
               "whitespace");
  ExpectReject("config.reject.inline_comment_no_space", m, head + tail + "solver=hll#x\n", 6,
               "solver", "not one of");
  ExpectReject("config.reject.lone_cr_separator", m, head + "nr=256\rsolver=hll\n" + tail, 3, "nr",
               "");
  ExpectReject("config.reject.second_equals", m, head + "label=a=b\n" + tail, 3, "label",
               "second '='");
  ExpectReject("config.reject.key_with_space", m, head + "n r=5\n" + tail, 3, "n r",
               "invalid key name");
  ExpectReject("config.reject.key_upper_first", m, head + "Gamma=1.5\n" + tail, 3, "Gamma",
               "invalid key name");
  ExpectReject("config.reject.key_digit_first", m, head + "1x=1\n" + tail, 3, "1x",
               "invalid key name");
  ExpectReject("config.reject.key_underscore_first", m, head + "_x=1\n" + tail, 3, "_x",
               "invalid key name");
  ExpectReject("config.reject.key_hyphen", m, head + "a-b=1\n" + tail, 3, "a-b",
               "invalid key name");
  ExpectReject("config.reject.key_non_ascii", m, head + "g\xC3\xA4mma=1\n" + tail, 3, "",
               "invalid key name");
  ExpectReject("config.reject.unknown_key", m, head + "unknown_key=1\n" + tail, 3, "unknown_key",
               "unknown key");
  ExpectReject("config.reject.unit_mismatch_km", m, head + "r_min_km=1\n" + tail, 3, "r_min_km",
               "unit mismatch");
  ExpectReject("config.reject.unit_case_b0_t", m, head + "b0_t=1\n" + tail, 3, "b0_t",
               "unit mismatch");
  ExpectReject("config.reject.key_case_sensitive", m, head + "Nr=4\n" + tail, 3, "Nr",
               "invalid key name");
  ExpectReject("config.reject.key_case_inner", m, head + "nR=4\n" + tail, 3, "nR", "unknown key");
  ExpectReject("config.reject.missing_required", m, head + "gamma=1.5\nr_min_m=1\n", 0, "nr",
               "required count key is missing");
  ExpectReject("config.reject.empty_input_missing_required", m, "", 0, "gamma", "missing");

  // Ranges (exclusive and inclusive bounds; schema in BuildMainSchema).
  ExpectReject("config.reject.real_at_exclusive_min", m, head + tail + "cfl=0\n", 6, "cfl",
               "outside");
  ExpectReject("config.reject.real_above_inclusive_max", m, head + tail + "cfl=1.0000000000000002\n",
               6, "cfl", "outside");
  ExpectReject("config.reject.gamma_equal_1", m, head + "gamma=1\nr_min_m=1\nnr=4\n", 3, "gamma",
               "outside");
  ExpectReject("config.reject.negative_length", m, head + "gamma=1.5\nr_min_m=-1\nnr=4\n", 4,
               "r_min_m", "outside");
  ExpectReject("config.reject.theta_next_double_above_pi", m,
               head + tail + "theta_max_rad=3.1415926535897936\n", 6, "theta_max_rad", "outside");
  ExpectReject("config.reject.count_below_min", m, head + "gamma=1.5\nr_min_m=1\nnr=0\n", 5, "nr",
               "outside");
  ExpectReject("config.reject.count_above_max", m, head + "gamma=1.5\nr_min_m=1\nnr=1000001\n", 5,
               "nr", "outside");
  ExpectReject("config.reject.count_halvings_9", m, head + tail + "max_halvings=9\n", 6,
               "max_halvings", "outside");
  ExpectReject("config.reject.integer_above_max", m, head + tail + "offset=101\n", 6, "offset",
               "outside");
  ExpectReject("config.reject.integer_below_min", m, head + tail + "offset=-101\n", 6, "offset",
               "outside");

  // Inclusive bounds are accepted.
  {
    const auto r = ParseConfig(head + "gamma=1.0000000000000002\nr_min_m=1\nnr=1000000\n"
                                      "cfl=1\ntheta_max_rad=3.141592653589793\nmax_halvings=0\n"
                                      "offset=-100\n",
                               m);
    const auto r2 = ParseConfig(head + "gamma=1.5\nr_min_m=1\nnr=1\ntheta_max_rad=0\noffset=100\n", m);
    Report("config.inclusive_bounds_accepted", r.ok() && r2.ok(),
           std::string(r.ok() ? "ok" : r.error().detail) + " / " + (r2.ok() ? "ok" : r2.error().detail),
           "ok / ok");
  }

  // Enumerations, booleans, string tokens.
  ExpectReject("config.reject.enum_case", m, head + tail + "solver=HLLD\n", 6, "solver",
               "not one of");
  ExpectReject("config.reject.enum_unknown", m, head + tail + "solver=roe\n", 6, "solver",
               "not one of");
  ExpectReject("config.reject.enum_near_miss", m,
               "schema=amhd-run-1\nproblem=solar-cap-2\n" + tail, 2, "problem", "not one of");
  for (const char* b : {"True", "TRUE", "1", "0", "yes", "no", "on", "false."})
    ExpectReject(std::string("config.reject.boolean[") + b + "]", m,
                 head + tail + "compare_columns=" + b + "\n", 6, "compare_columns",
                 "only 'true' or 'false'");
  ExpectReject("config.reject.string_non_ascii", m, head + tail + "label=caf\xC3\xA9\n", 6, "label",
               "non-ASCII");
  ExpectReject("config.reject.string_semicolon", m, head + tail + "label=a;b\n", 6, "label",
               "not a token");
  ExpectReject("config.reject.string_quotes", m, head + tail + "label=\"x\"\n", 6, "label",
               "not a token");

  // A reported failure must not depend on earlier valid lines.
  ExpectReject("config.reject.unknown_after_comment_block", m,
               "# c1\n\n   # c2\n" + head + tail + "\n\nbogus=1\n", 11, "bogus", "unknown key");
}

// ---------------------------------------------------------------------------
// Schema construction (programming errors)
// ---------------------------------------------------------------------------
void SchemaTests() {
  {
    ConfigSchema s;
    std::string failure;
    const bool ok = BuildMainSchema(s, &failure);
    Report("schema.main_with_unit_suffixes_T_Pa_kg_m3", ok && s.specs().size() == 16,
           ok ? std::to_string(s.specs().size()) + " keys" : failure, "16 keys");
  }
  ConfigSchema s;
  ExpectSchemaReject("schema.reject.unit_missing_from_name", s.AddReal("r_min", "_m", RealRange::Any()),
                     s, "r_min");
  ExpectSchemaReject("schema.reject.unit_wrong_suffix",
                     s.AddReal("rho0_kg_m4", "_kg_m3", RealRange::Positive()), s, "rho0_kg_m4");
  ExpectSchemaReject("schema.reject.unit_case_mismatch", s.AddReal("b0_t", "_T", RealRange::Any()), s,
                     "b0_t");
  ExpectSchemaReject("schema.reject.key_is_only_suffix", s.AddReal("_m", "_m", RealRange::Any()), s,
                     "_m");
  ExpectSchemaReject("schema.reject.key_equals_suffix_body", s.AddReal("m", "_m", RealRange::Any()),
                     s, "m");
  ExpectSchemaReject("schema.reject.unit_without_underscore",
                     s.AddReal("speedm", "m", RealRange::Any()), s, "speedm");
  ExpectSchemaReject("schema.reject.unit_lone_underscore", s.AddReal("x_", "_", RealRange::Any()), s,
                     "x_");
  ExpectSchemaReject("schema.reject.unit_hyphen", s.AddReal("v_m-s", "_m-s", RealRange::Any()), s,
                     "v_m-s");
  ExpectSchemaReject("schema.reject.unit_double_underscore",
                     s.AddReal("v__m", "__m", RealRange::Any()), s, "v__m");
  ExpectSchemaReject("schema.reject.stem_trailing_underscore",
                     s.AddReal("v__m", "_m", RealRange::Any()), s, "v__m");
  ExpectSchemaReject("schema.reject.dimensionless_upper_case",
                     s.AddReal("b0_T", "", RealRange::Any()), s, "b0_T");
  ExpectSchemaReject("schema.reject.key_upper_first", s.AddBoolean("Flag"), s, "Flag");
  ExpectSchemaReject("schema.reject.key_empty", s.AddBoolean(""), s, "");
  ExpectSchemaReject("schema.reject.count_unit_mismatch",
                     s.AddCount("steps", "_s", CountRange{}), s, "steps");
  ExpectSchemaReject("schema.reject.real_nan_bound",
                     s.AddReal("x", "", RealRange::Closed(std::nan(""), 1.0)), s, "x");
  ExpectSchemaReject("schema.reject.real_min_above_max", s.AddReal("x", "", RealRange::Closed(2, 1)),
                     s, "x");
  ExpectSchemaReject("schema.reject.real_empty_open_interval",
                     s.AddReal("x", "", RealRange::Make(0.0, false, 0.0, true)), s, "x");
  ExpectSchemaReject("schema.reject.real_default_out_of_range",
                     s.AddReal("cfl", "", RealRange::Make(0.0, false, 1.0, true), 1.5), s, "cfl");
  ExpectSchemaReject("schema.reject.real_default_at_exclusive_bound",
                     s.AddReal("cfl", "", RealRange::Make(0.0, false, 1.0, true), 0.0), s, "cfl");
  ExpectSchemaReject("schema.reject.real_default_nan",
                     s.AddReal("x", "", RealRange::Any(), std::nan("")), s, "x");
  ExpectSchemaReject("schema.reject.real_default_inf",
                     s.AddReal("x", "", RealRange::Any(), std::numeric_limits<double>::infinity()), s,
                     "x");
  ExpectSchemaReject("schema.reject.real_default_subnormal",
                     s.AddReal("x", "", RealRange::Any(), 1e-310), s, "x");
  ExpectSchemaReject("schema.reject.count_min_above_max", s.AddCount("n", "", CountRange{5, 1}), s,
                     "n");
  ExpectSchemaReject("schema.reject.count_default_out_of_range",
                     s.AddCount("n", "", CountRange{1, 5}, std::uint64_t{0}), s, "n");
  ExpectSchemaReject("schema.reject.integer_default_out_of_range",
                     s.AddInteger("k", "", IntegerRange{-1, 1}, std::int64_t{2}), s, "k");
  ExpectSchemaReject("schema.reject.enum_empty", s.AddEnumeration("mode", {}), s, "mode");
  ExpectSchemaReject("schema.reject.enum_duplicate_token", s.AddEnumeration("mode", {"a", "a"}), s,
                     "mode");
  ExpectSchemaReject("schema.reject.enum_invalid_token", s.AddEnumeration("mode", {"a b"}), s,
                     "mode");
  ExpectSchemaReject("schema.reject.enum_default_not_allowed",
                     s.AddEnumeration("mode", {"hll", "hlld"}, std::string("roe")), s, "mode");
  ExpectSchemaReject("schema.reject.string_default_not_token",
                     s.AddString("label", std::string("a b")), s, "label");
  {
    const Status first = s.AddBoolean("flag", false);
    const Status second = s.AddReal("flag", "", RealRange::Any());
    const KeySpec* k = s.Find("flag");
    const bool ok = first.ok() && !second.ok() && second.error().code == Code::invalid_input &&
                    k != nullptr && k->type == ConfigType::boolean;
    Report("schema.reject.duplicate_key_keeps_first", ok,
           second.ok() ? "accepted" : second.error().detail,
           "invalid_input; first declaration (boolean) retained");
  }
}

}  // namespace

int main() {
  std::printf("test_config: strict key=value parser and SHA-256 (FIPS 180-4)\n");
  Sha256Tests();
  SchemaTests();
  ConfigSchema main_schema;
  std::string failure;
  if (!BuildMainSchema(main_schema, &failure)) {
    Report("config.main_schema", false, failure, "schema builds");
  } else {
    PositiveTests(main_schema);
    RealFormTests();
    IntegerFormTests();
    RejectionTests(main_schema);
  }
  std::printf("SUMMARY test_config: PASS=%d FAIL=%d SKIP=%d\n", g_pass, g_fail, g_skip);
  return g_fail == 0 ? 0 : 1;
}
