// tests/test_codec.cpp -- unit tests of the archive codec (amps_mhd/schema.hpp)
// on bytes in memory.  No file is touched; links the codec library only.
//
// What is checked (proposal v3, Appendix C1/C2)
//   * scalars: the one accepted spelling of integers and binary64 numbers,
//     and every rejected spelling (padding, sign, nan, inf, hexadecimal,
//     shortened or lengthened digits, numbers that do not round-trip);
//   * metadata: every syntactic rule, each with a malformed input;
//   * index.tsv: every row rule, each with a malformed input, including
//     absolute paths, parent traversal, duplicates, unsorted rows and integer
//     overflow in shapes and byte counts;
//   * little-endian array encoding against bytes written out by hand;
//   * the amhd-series-1 root, cut, lineage, inventory and content rules.
//
// Oracles: byte strings and digit strings written by hand from the format
// rules; the C library's printf("%.17g") in the "C" locale for the canonical
// number text; IEEE-754 bit patterns.  Nothing is compared with a value
// previously produced by the code under test.
//
// One SKIP line (not counted) is printed when the host has no locale with a
// comma decimal separator for the locale-independence probe.
#include <algorithm>
#include <cfloat>
#include <clocale>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <locale>
#include <string>
#include <vector>

#include "amps_mhd/schema.hpp"
#include "amps_mhd/sha256.hpp"
#include "fixture_values.hpp"
#include "test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::Archive;
using amhd_archive_test::Checker;

namespace {

std::string CPrintf17(double value) {
  char buf[64];
  std::snprintf(buf, sizeof buf, "%.17g", value);
  return buf;
}

double FromBits(std::uint64_t bits) {
  double value = 0.0;
  std::memcpy(&value, &bits, sizeof value);
  return value;
}

const char* const kDigestA = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";
const char* const kDigestB = "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";

std::string IndexText(const std::vector<std::string>& rows) {
  std::string text = "path\tkind\tdtype\tshape\tunit\tbytes\tsha256\n";
  for (const std::string& row : rows) text += row + "\n";
  return text;
}

// A valid series description used as the starting point of the root tests.
SeriesInfo GoodInfo() {
  SeriesInfo info;
  info.run_id = "run-1";
  info.index_digest = kDigestA;
  info.code_revision = "1dfd438";
  info.code_tree_digest = kDigestB;
  info.config_digest = kDigestA;
  info.compiler = "g++ 9.4.0 -O3";
  info.cuts = 2;
  info.frame = "controlled-inertial";
  info.origin = "controlled";
  info.clock = "synthetic";
  info.nr = 3;
  info.ntheta = 2;
  info.tag_names = {"ejecta"};
  info.gamma = 5.0 / 3.0;
  info.mu0_H_m = 1.25663706212e-6;
  info.potential = "none";
  info.eos = "ideal-gamma-1";
  info.composition = "unspecified";
  info.coverage_begin_s = 0.0;
  info.coverage_end_s = 10.0;
  info.capabilities = {"fluid", "magnetic"};
  return info;
}

CutInfo GoodCut(std::uint64_t ordinal) {
  CutInfo cut;
  cut.ordinal = ordinal;
  cut.elapsed_s = 10.0 * static_cast<double>(ordinal);
  cut.origin = "controlled";
  cut.accepted_steps = 5 * ordinal;
  cut.generation = 7 + ordinal;
  cut.predecessor_digest = ordinal == 0 ? kZeroDigest : kDigestA;
  cut.grid_digest = kDigestB;
  cut.scope = "full";
  cut.capability_mask = 3;
  cut.dt_s = 0.5;
  cut.cfl = 0.35;
  cut.min_rho_kg_m3 = 1e-14;
  cut.min_p_Pa = 1e-7;
  cut.max_div_b_residual = 0.0;
  cut.fallbacks_total = ordinal;
  cut.rejections_total = ordinal;
  return cut;
}

// The inventory rows the normative rules require for `info` (digests are
// placeholders; only names, kinds, dtypes, shapes and units matter here).
std::vector<IndexRow> GoodInventory(const SeriesInfo& info) {
  std::vector<IndexRow> rows;
  const auto add = [&rows](const std::string& path, const RecordRule& rule) {
    IndexRow row;
    row.path = path;
    row.kind = rule.kind;
    row.dtype = rule.dtype;
    row.shape = rule.shape;
    row.unit = rule.unit;
    row.sha256 = kDigestA;
    if (rule.kind == Kind::array) {
      row.bytes = ElementCount(rule.shape).value() * DTypeSize(rule.dtype);
    } else {
      row.bytes = 10;
    }
    rows.push_back(row);
  };
  RecordRule config;
  config.kind = Kind::config;
  config.dtype = DType::utf8;
  config.unit = "-";
  add("config.txt", config);
  for (const RecordRule& rule : GridRecordRules(info)) add(rule.file_name, rule);
  for (std::uint64_t k = 0; k < info.cuts; ++k) {
    for (const RecordRule& rule : CutRecordRules(info)) {
      if (rule.required) add(CutRecordPath(k, rule.file_name), rule);
    }
  }
  std::sort(rows.begin(), rows.end(), [](const IndexRow& a, const IndexRow& b) { return a.path < b.path; });
  return rows;
}

}  // namespace

int main() {
  Checker check;

  // =========================================================================
  // Integers (C1: "decimal integers with no padding")
  // =========================================================================
  check.Equal("u64.format_zero", FormatU64(0), "0");
  check.Equal("u64.format_max", FormatU64(std::numeric_limits<std::uint64_t>::max()), "18446744073709551615");
  {
    Result<std::uint64_t> max = ParseU64("18446744073709551615");
    check.True("u64.parse_max", max.ok() && max.value() == std::numeric_limits<std::uint64_t>::max(),
               "2^64-1 is accepted");
    Result<std::uint64_t> zero = ParseU64("0");
    check.True("u64.parse_zero", zero.ok() && zero.value() == 0, "0 is accepted");
  }
  for (const char* bad : {"", "00", "01", "007", "+1", "-1", " 1", "1 ", "1e3", "0x10", "1.0",
                          "18446744073709551616", "99999999999999999999", "184467440737095516150"}) {
    check.Refused(std::string("u64.reject '") + bad + "'", ParseU64(bad), Code::corrupt);
  }

  // =========================================================================
  // Floating numbers (C1: "floating numbers in the C locale with round-trip
  // precision"): exactly the "%.17g" text of a finite binary64.
  // =========================================================================
  const struct {
    double value;
    const char* text;  // written by hand: 17 significant digits, C "%g" style
  } literals[] = {
      {0.0, "0"},
      {-0.0, "-0"},
      {1.0, "1"},
      {-2.5, "-2.5"},
      {10.0, "10"},
      {0.35, "0.34999999999999998"},
      {0.1, "0.10000000000000001"},
      {5.0 / 3.0, "1.6666666666666667"},
      {1e20, "1e+20"},
      {1e-14, "1e-14"},
      {1.5e-7, "1.4999999999999999e-07"},
      {DBL_MAX, "1.7976931348623157e+308"},
      {DBL_MIN, "2.2250738585072014e-308"},
      {4.9406564584124654e-324, "4.9406564584124654e-324"},
      {3.14159265358979323846, "3.1415926535897931"},
  };
  for (const auto& literal : literals) {
    Result<std::string> text = FormatF64(literal.value);
    check.Equal(std::string("f64.format ") + literal.text, text.ok() ? text.value() : "error", literal.text);
    Result<double> back = ParseF64(literal.text);
    check.True(std::string("f64.parse ") + literal.text,
               back.ok() && amhd_archive_test::Bits(back.value()) == amhd_archive_test::Bits(literal.value),
               "parses back to the identical bit pattern");
  }
  {
    // 4000 keyed bit patterns (all exponents, both signs, subnormals): the
    // canonical text equals the C library's "%.17g" in the "C" locale and
    // parses back bit for bit.
    int mismatched_text = 0, mismatched_bits = 0, finite = 0;
    for (std::uint64_t k = 0; k < 4000; ++k) {
      const double value = FromBits(amhd_archive_test::KeyedU64(7, "f64-probe", 0, k));
      if (!std::isfinite(value)) continue;
      ++finite;
      Result<std::string> text = FormatF64(value);
      if (!text.ok() || text.value() != CPrintf17(value)) ++mismatched_text;
      Result<double> back = text.ok() ? ParseF64(text.value()) : Result<double>(0.0);
      if (!back.ok() || amhd_archive_test::Bits(back.value()) != amhd_archive_test::Bits(value)) ++mismatched_bits;
    }
    check.Report("f64.canonical_text_equals_C_printf", mismatched_text == 0 && finite > 3900,
                 std::to_string(mismatched_text) + " mismatches in " + std::to_string(finite),
                 "0 mismatches against printf(\"%.17g\")");
    check.Report("f64.round_trip_bit_for_bit", mismatched_bits == 0,
                 std::to_string(mismatched_bits) + " mismatches in " + std::to_string(finite), "0 mismatches");
  }
  check.Refused("f64.format_nan", FormatF64(std::numeric_limits<double>::quiet_NaN()), Code::invalid_input);
  check.Refused("f64.format_inf", FormatF64(std::numeric_limits<double>::infinity()), Code::invalid_input);
  for (const char* bad : {
           "",          "nan",     "NaN",       "-nan",    "inf",     "-inf",  "infinity", "Infinity",
           "1e999",     "-1e999",  "0x1p3",     "+1",      "1E5",     "1e5",   "1e+5",     "1e+020",
           "0.1",       "0.350",   "00.5",      ".5",      "5.",      "1,5",   " 1",       "1 ",
           "1.0",       "-0.0",    "0.35",      "1.6666666666666666",
           "0.40000000000000003",  // not the image of any binary64
           "0.34999999999999997779553950749686919152736663818359375",  // exact value, too many digits
           "1e-400",    "1.2.3",   "--1",       "1e",      "e5"}) {
    check.Refused(std::string("f64.reject '") + bad + "'", ParseF64(bad), Code::corrupt);
  }
  {
    // Locale independence: with a comma-decimal process locale the canonical
    // text must still use '.' and "0.5" must still parse.
    const std::string saved = std::setlocale(LC_ALL, nullptr);
    const std::locale saved_cpp = std::locale();
    bool probed = false;
    for (const char* name : {"en_DK.utf8", "de_DE.UTF-8", "de_DE.utf8", "fr_FR.UTF-8", "fr_FR.utf8", "ru_RU.UTF-8"}) {
      if (std::setlocale(LC_ALL, name) == nullptr) continue;
      char probe[16];
      std::snprintf(probe, sizeof probe, "%.1f", 0.5);
      if (std::string(probe) != "0,5") continue;
      try {
        std::locale::global(std::locale(name));
      } catch (...) {
        continue;
      }
      Result<std::string> text = FormatF64(0.5);
      Result<double> back = ParseF64("0.5");
      Result<double> comma = ParseF64("0,5");
      std::setlocale(LC_ALL, saved.c_str());
      std::locale::global(saved_cpp);
      check.Report("f64.locale_independent", text.ok() && text.value() == "0.5" && back.ok() &&
                                                 back.value() == 0.5 && !comma.ok(),
                   std::string("under ") + name + ": format " + (text.ok() ? text.value() : "error") +
                       ", parse 0.5 " + (back.ok() ? "ok" : "refused") + ", parse 0,5 " +
                       (comma.ok() ? "ACCEPTED" : "refused"),
                   "format 0.5, parse 0.5 ok, parse 0,5 refused");
      probed = true;
      break;
    }
    std::setlocale(LC_ALL, saved.c_str());
    std::locale::global(saved_cpp);
    if (!probed) std::printf("SKIP f64.locale_independent | no comma-decimal locale on this host\n");
  }

  // =========================================================================
  // Tokens
  // =========================================================================
  check.True("digest.accept", IsDigestHex(kDigestA) && IsDigestHex(kZeroDigest), "64 lowercase hex");
  check.True("digest.reject_upper", !IsDigestHex(std::string(64, 'A')), "upper case refused");
  check.True("digest.reject_short", !IsDigestHex(std::string(63, 'a')), "63 characters refused");
  check.True("digest.reject_long", !IsDigestHex(std::string(65, 'a')), "65 characters refused");
  check.True("digest.reject_nonhex", !IsDigestHex(std::string(63, 'a') + "g"), "non-hex refused");
  check.True("key.accept", IsKey("mu0_H_m") && IsKey("_x") && IsKey("a1"), "ASCII identifiers");
  check.True("key.reject", !IsKey("") && !IsKey("1a") && !IsKey("a-b") && !IsKey("a b") && !IsKey("a.b") &&
                               !IsKey("\xc3\xa9") && !IsKey(std::string(65, 'a')),
             "empty, leading digit, '-', blank, '.', non-ASCII, over-long refused");
  check.True("identifier.accept", IsIdentifier("amhd-series-1") && IsIdentifier("1dfd438+dirty") &&
                                      IsIdentifier("2000-07-14T10:00:00"),
             "token alphabet");
  check.True("identifier.reject", !IsIdentifier("") && !IsIdentifier("a b") && !IsIdentifier("a\tb") &&
                                      !IsIdentifier("a=b") && !IsIdentifier("\xc3\xa9"),
             "empty, blank, tab, '=', non-ASCII refused");
  check.True("utf8.accept", IsValidUtf8("plain") && IsValidUtf8("\xc3\xa9") && IsValidUtf8("\xe2\x82\xac") &&
                                IsValidUtf8("\xf0\x9f\x98\x80"),
             "1- to 4-byte sequences");
  check.True("utf8.reject", !IsValidUtf8("\xc0\xaf") && !IsValidUtf8("\xed\xa0\x80") &&
                                !IsValidUtf8("\xf4\x90\x80\x80") && !IsValidUtf8("\xe2\x82") &&
                                !IsValidUtf8("\x80") && !IsValidUtf8("\xff"),
             "overlong, surrogate, above U+10FFFF, truncated, stray continuation, 0xFF refused");

  // =========================================================================
  // Metadata (C1, first bullet)
  // =========================================================================
  {
    const std::string good = "a=1\nb=two words\nc=\nmu0_H_m=1.2566370621199999e-06\n";
    Result<Metadata> parsed = ParseMetadata(good);
    check.Accepted("meta.parse_good", parsed);
    if (parsed.ok()) {
      check.Equal("meta.format_is_identity", parsed.value().Format(), good);
      check.True("meta.typed_u64", parsed.value().GetU64("a").ok() && parsed.value().GetU64("a").value() == 1,
                 "a parses as 1");
      check.True("meta.typed_f64", parsed.value().GetF64("mu0_H_m").ok(), "canonical number accepted");
      check.Refused("meta.get_missing_key", parsed.value().GetText("zzz"), Code::corrupt, {"zzz", "missing"});
      check.Refused("meta.get_empty_value", parsed.value().GetText("c"), Code::corrupt, {"'c'", "empty"});
      check.Refused("meta.get_u64_of_text", parsed.value().GetU64("b"), Code::corrupt, {"'b'"});
      check.True("meta.empty_list", parsed.value().GetIdentifierList("c").ok() &&
                                        parsed.value().GetIdentifierList("c").value().empty(),
                 "an empty value is the empty list");
      check.Refused("meta.unknown_key_closed_set", parsed.value().RequireExactKeys({"a", "b", "c"}),
                    Code::corrupt, {"unknown key", "mu0_H_m"});
      check.Refused("meta.missing_required_key",
                    parsed.value().RequireExactKeys({"a", "b", "c", "mu0_H_m", "needed"}), Code::corrupt,
                    {"required key", "needed"});
    }
  }
  const struct {
    const char* name;
    std::string bytes;
    const char* needle;
  } bad_metadata[] = {
      {"duplicate_key", "a=1\na=2\n", "duplicate key"},
      {"duplicate_key_not_adjacent", "a=1\nb=2\na=3\n", "duplicate key"},
      {"unsorted_keys", "b=1\na=2\n", "sorted"},
      {"unsorted_upper_after_lower", "a=1\nB=2\n", "sorted"},
      {"tab_in_value", "a=1\tx\n", "tab"},
      {"crlf_line_ending", "a=1\r\nb=2\r\n", "carriage return"},
      {"missing_final_lf", "a=1\nb=2", "final LF"},
      {"empty_file", "", "empty"},
      {"blank_line", "a=1\n\nb=2\n", "blank line"},
      {"no_equals", "a=1\nnonsense\n", "key=value"},
      {"key_leading_digit", "1a=1\n", "identifier"},
      {"key_with_dash", "a-b=1\n", "identifier"},
      {"key_with_space", "a =1\n", "identifier"},
      {"key_empty", "=1\n", "identifier"},
      {"key_non_ascii", "\xc3\xa9=1\n", "identifier"},
      {"value_leading_space", "a= 1\n", "space"},
      {"value_trailing_space", "a=1 \n", "space"},
      {"value_nul_byte", std::string("a=1\0x\n", 6), "control character"},
      {"value_escape_byte", "a=\x1b[0m\n", "control character"},
      {"value_invalid_utf8", "a=\xff\xfe\n", "UTF-8"},
      {"byte_order_mark", "\xef\xbb\xbf" "a=1\n", "identifier"},
      {"comment_line", "# comment\na=1\n", "key=value"},
  };
  for (const auto& bad : bad_metadata) {
    check.Refused(std::string("meta.reject_") + bad.name, ParseMetadata(bad.bytes), Code::corrupt, {bad.needle});
  }
  check.Refused("meta.reject_oversize", ParseMetadata("a=" + std::string(kMaxMetadataBytes, 'x') + "\n"),
                Code::corrupt, {"larger"});
  {
    Metadata m;
    check.Refused("meta.set_tab", m.Set("a", "x\ty"), Code::invalid_input, {"tab"});
    check.Refused("meta.set_newline", m.Set("a", "x\ny"), Code::invalid_input, {"newline"});
    check.Refused("meta.set_bad_key", m.Set("a b", "x"), Code::invalid_input, {"identifier"});
    check.Refused("meta.set_nan", m.SetF64("a", std::numeric_limits<double>::quiet_NaN()), Code::invalid_input,
                  {"non-finite"});
    check.Refused("meta.set_inf", m.SetF64("a", -std::numeric_limits<double>::infinity()), Code::invalid_input,
                  {"non-finite"});
    check.Accepted("meta.set_once", m.Set("a", "x"));
    check.Refused("meta.set_twice", m.Set("a", "y"), Code::invalid_input, {"twice"});
    check.Accepted("meta.set_vector", m.SetF64List("v", {1.0, 0.0, -0.5}));
    check.Equal("meta.vector_single_spaces", m.entries().at("v"), "1 0 -0.5");
  }
  {
    // Typed values inside otherwise well-formed metadata.
    Result<Metadata> m = ParseMetadata("d2=1  2\ni=007\nlist=a  b\nn=nan\nq=inf\nr=0.1\nrep=a a\nv3=1 2\n");
    check.Accepted("meta.parse_typed_fixture", m);
    if (m.ok()) {
      check.Refused("meta.padded_integer", m.value().GetU64("i"), Code::corrupt, {"padded"});
      check.Refused("meta.nan", m.value().GetF64("n"), Code::corrupt, {"'n'"});
      check.Refused("meta.infinity", m.value().GetF64("q"), Code::corrupt, {"'q'"});
      check.Refused("meta.number_not_round_trip", m.value().GetF64("r"), Code::corrupt, {"round-trip"});
      check.Refused("meta.vector_double_space", m.value().GetF64List("d2", 2), Code::corrupt, {"'d2'"});
      check.Refused("meta.vector_wrong_count", m.value().GetF64List("v3", 3), Code::corrupt, {"expected 3"});
      check.Refused("meta.list_double_space", m.value().GetIdentifierList("list"), Code::corrupt, {"single spaces"});
      check.Refused("meta.list_repeated_entry", m.value().GetIdentifierList("rep"), Code::corrupt, {"repeated"});
    }
  }

  // =========================================================================
  // Text records
  // =========================================================================
  check.Accepted("table.good", ValidateTable("a\tb\n1\t2\n3\t4\n"));
  check.Refused("table.ragged", ValidateTable("a\tb\n1\n"), Code::corrupt, {"fields"});
  check.Refused("table.empty_field", ValidateTable("a\tb\n1\t\n"), Code::corrupt, {"empty field"});
  check.Refused("table.blank_line", ValidateTable("a\tb\n\n"), Code::corrupt, {"empty field"});
  check.Refused("table.crlf", ValidateTable("a\tb\r\n"), Code::corrupt, {"carriage return"});
  check.Refused("table.no_final_lf", ValidateTable("a\tb"), Code::corrupt, {"LF"});
  check.Refused("table.empty", ValidateTable(""), Code::corrupt, {"empty"});
  check.Accepted("text.good", ValidateTextRecord("line one\nline two\n"));
  check.Refused("text.tab", ValidateTextRecord("a\tb\n"), Code::corrupt, {"control"});
  check.Refused("text.invalid_utf8", ValidateTextRecord("\xc0\xaf\n"), Code::corrupt, {"UTF-8"});

  // =========================================================================
  // Inventory rows (C1, second bullet)
  // =========================================================================
  {
    IndexRow row;
    row.path = "epochs/0000000001/mass.bin";
    row.kind = Kind::array;
    row.dtype = DType::f64;
    row.shape = {3, 2};
    row.unit = "kg";
    row.bytes = 48;
    row.sha256 = kDigestA;
    check.Equal("index.row_text", FormatIndexRow(row),
                std::string("epochs/0000000001/mass.bin\tarray\tf64\t3,2\tkg\t48\t") + kDigestA + "\n");
    check.Accepted("index.row_valid", ValidateIndexRow(row));
    IndexRow text;
    text.path = "config.txt";
    text.kind = Kind::config;
    text.dtype = DType::utf8;
    text.unit = "-";
    text.bytes = 90;
    text.sha256 = kDigestB;
    check.Equal("index.text_row_text", FormatIndexRow(text),
                std::string("config.txt\tconfig\tutf8\t-\t-\t90\t") + kDigestB + "\n");
    Result<std::string> formatted = FormatIndex({text, row}, "series.txt");
    check.Accepted("index.format", formatted);
    if (formatted.ok()) {
      Result<std::vector<IndexRow>> parsed = ParseIndex(formatted.value(), "series.txt");
      check.True("index.parse_round_trip",
                 parsed.ok() && parsed.value().size() == 2 && parsed.value()[0] == text && parsed.value()[1] == row,
                 "rows parse back identically");
    }
    check.Refused("index.format_unsorted", FormatIndex({row, text}, "series.txt"), Code::corrupt, {"sorted"});
    check.Refused("index.format_duplicate", FormatIndex({text, text}, "series.txt"), Code::corrupt, {"duplicate"});
  }
  const std::string a48 = std::string("\tarray\tf64\t3,2\tkg\t48\t") + kDigestA;
  const struct {
    const char* name;
    std::string bytes;
    const char* needle;
  } bad_index[] = {
      {"wrong_header", "path kind dtype shape unit bytes sha256\n", "header"},
      {"missing_final_lf", "path\tkind\tdtype\tshape\tunit\tbytes\tsha256\na.bin" + a48, "LF"},
      {"empty", "", "empty"},
      {"six_fields", IndexText({std::string("a.bin\tarray\tf64\t3,2\tkg\t") + kDigestA}), "7 tab-separated"},
      {"eight_fields", IndexText({"a.bin" + a48 + "\textra"}), "7 tab-separated"},
      {"empty_field", IndexText({std::string("a.bin\tarray\tf64\t3,2\t\t48\t") + kDigestA}), "empty field"},
      {"crlf", IndexText({"a.bin" + a48 + "\r"}), "carriage return"},
      {"unknown_kind", IndexText({std::string("a.bin\tblob\tf64\t3,2\tkg\t48\t") + kDigestA}), "unknown kind"},
      {"unknown_dtype", IndexText({std::string("a.bin\tarray\tf32\t3,2\tkg\t24\t") + kDigestA}), "unknown dtype"},
      {"kind_upper_case", IndexText({std::string("a.bin\tArray\tf64\t3,2\tkg\t48\t") + kDigestA}), "unknown kind"},
      {"shape_zero_extent", IndexText({std::string("a.bin\tarray\tf64\t3,0\tkg\t0\t") + kDigestA}), "zero"},
      {"shape_padded", IndexText({std::string("a.bin\tarray\tf64\t03,2\tkg\t48\t") + kDigestA}), "padded"},
      {"shape_empty_extent", IndexText({std::string("a.bin\tarray\tf64\t3,,2\tkg\t48\t") + kDigestA}), "shape"},
      {"shape_negative", IndexText({std::string("a.bin\tarray\tf64\t-3,2\tkg\t48\t") + kDigestA}), "shape"},
      {"shape_product_overflow",
       IndexText({std::string("a.bin\tarray\tf64\t4294967296,4294967296\tkg\t48\t") + kDigestA}), "overflow"},
      {"shape_extent_overflow",
       IndexText({std::string("a.bin\tarray\tf64\t18446744073709551616\tkg\t48\t") + kDigestA}), "overflow"},
      {"byte_count_overflow_of_product",
       IndexText({std::string("a.bin\tarray\tf64\t4611686018427387904\tkg\t0\t") + kDigestA}), "overflow"},
      {"bytes_field_overflow",
       IndexText({std::string("a.bin\tarray\tf64\t3,2\tkg\t99999999999999999999\t") + kDigestA}), "overflow"},
      {"bytes_inconsistent", IndexText({std::string("a.bin\tarray\tf64\t3,2\tkg\t47\t") + kDigestA}), "inconsistent"},
      {"bytes_padded", IndexText({std::string("a.bin\tarray\tf64\t3,2\tkg\t048\t") + kDigestA}), "padded"},
      {"too_many_dimensions",
       IndexText({std::string("a.bin\tarray\tu8\t1,1,1,1,1,1,1,1,1\t1\t1\t") + kDigestA}), "dimensions"},
      {"sha_upper_case", IndexText({"a.bin\tarray\tf64\t3,2\tkg\t48\t" + std::string(64, 'A')}), "sha256"},
      {"sha_short", IndexText({"a.bin\tarray\tf64\t3,2\tkg\t48\t" + std::string(63, 'a')}), "sha256"},
      {"absolute_path", IndexText({"/etc/passwd.bin" + a48}), "absolute path"},
      {"parent_traversal", IndexText({"epochs/../x.bin" + a48}), "parent traversal"},
      {"parent_traversal_leading", IndexText({"../x.bin" + a48}), "parent traversal"},
      {"dot_component", IndexText({"./a.bin" + a48}), "'.'"},
      {"empty_component", IndexText({"a//b.bin" + a48}), "empty component"},
      {"trailing_slash", IndexText({std::string("a/\tarray\tf64\t3,2\tkg\t48\t") + kDigestA}), "empty component"},
      {"backslash", IndexText({"a\\b.bin" + a48}), "character"},
      {"space_in_path", IndexText({"a b.bin" + a48}), "character"},
      {"hidden_component", IndexText({".hidden.bin" + a48}), "starting with"},
      {"non_ascii_path", IndexText({"\xc3\xa9.bin" + a48}), "character"},
      {"duplicate_rows", IndexText({"a.bin" + a48, "a.bin" + a48}), "duplicate record"},
      {"duplicate_rows_not_adjacent", IndexText({"a.bin" + a48, "b.bin" + a48, "a.bin" + a48}), "duplicate record"},
      {"unsorted_rows", IndexText({"b.bin" + a48, "a.bin" + a48}), "not sorted"},
      {"reserved_index", IndexText({std::string("index.tsv\ttable\tutf8\t-\t-\t10\t") + kDigestA}), "reserved"},
      // No kind admits the suffix-less name SEALED, so the suffix rule fires
      // before the reserved-name rule; either way the row is refused.
      {"seal_name_as_record", IndexText({std::string("SEALED\tmeta\tutf8\t-\t-\t65\t") + kDigestA}), "'SEALED'"},
      {"reserved_root", IndexText({std::string("series.txt\tmeta\tutf8\t-\t-\t10\t") + kDigestA}), "reserved"},
      {"array_without_bin_suffix", IndexText({"a.dat" + a48}), ".bin"},
      {"array_with_utf8", IndexText({std::string("a.bin\tarray\tutf8\t3,2\tkg\t48\t") + kDigestA}), "utf8"},
      {"array_without_shape", IndexText({std::string("a.bin\tarray\tf64\t-\tkg\t48\t") + kDigestA}), "extent"},
      {"array_without_unit", IndexText({std::string("a.bin\tarray\tf64\t3,2\t-\t48\t") + kDigestA}), "unit"},
      {"text_with_shape", IndexText({std::string("a.txt\tmeta\tutf8\t3\t-\t10\t") + kDigestA}), "shape '-'"},
      {"text_with_unit", IndexText({std::string("a.txt\tmeta\tutf8\t-\tkg\t10\t") + kDigestA}), "unit '-'"},
      {"text_with_numeric_dtype", IndexText({std::string("a.txt\tmeta\tf64\t-\t-\t10\t") + kDigestA}), "utf8"},
      {"meta_with_bin_suffix", IndexText({std::string("a.bin\tmeta\tutf8\t-\t-\t10\t") + kDigestA}), ".txt"},
      {"table_with_txt_suffix", IndexText({std::string("a.txt\ttable\tutf8\t-\t-\t10\t") + kDigestA}), ".tsv"},
      {"empty_text_record", IndexText({std::string("a.txt\tmeta\tutf8\t-\t-\t0\t") + kDigestA}), "empty"},
      {"unit_with_space", IndexText({std::string("a.bin\tarray\tf64\t3,2\tkg m\t48\t") + kDigestA}), "unit"},
      {"file_is_also_directory", IndexText({"a.bin" + a48, "a.bin/b.bin" + a48}), "also a directory"},
  };
  for (const auto& bad : bad_index) {
    check.Refused(std::string("index.reject_") + bad.name, ParseIndex(bad.bytes, "series.txt"), Code::corrupt,
                  {bad.needle});
  }
  check.Refused("shape.product_overflow", ElementCount({4294967296ull, 4294967296ull}), Code::corrupt, {"overflow"});
  check.Refused("shape.product_overflow_2", ElementCount({9223372036854775808ull, 2}), Code::corrupt, {"overflow"});
  check.Refused("shape.zero_extent", ElementCount({3, 0}), Code::corrupt, {"zero"});
  check.Refused("shape.rank_zero", ElementCount({}), Code::corrupt);
  check.Refused("shape.rank_nine", ElementCount({1, 1, 1, 1, 1, 1, 1, 1, 1}), Code::corrupt);
  {
    Result<std::uint64_t> n = ElementCount({4294967296ull, 4294967295ull});
    check.True("shape.large_product_exact", n.ok() && n.value() == 18446744069414584320ull,
               "2^32 * (2^32-1) is computed exactly");
  }
  check.Equal("cut.directory_zero", CutDirectory(0), "epochs/0000000000");
  check.Equal("cut.directory_max", CutDirectory(9999999999ull), "epochs/9999999999");
  check.Equal("cut.record_path", CutRecordPath(12, "mass.bin"), "epochs/0000000012/mass.bin");

  // =========================================================================
  // Raw arrays: explicit little-endian bytes (C1: "raw little-endian arrays")
  // =========================================================================
  check.True("le.host_binary64", HostBinary64Supported(), "the host stores IEEE-754 binary64");
  {
    const double values[2] = {1.0, -2.5};
    unsigned char bytes[16];
    EncodeF64(values, 2, bytes);
    const unsigned char expected[16] = {0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xf0, 0x3f,   // 0x3FF0000000000000
                                        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x04, 0xc0};  // 0xC004000000000000
    check.True("le.encode_f64", std::memcmp(bytes, expected, 16) == 0, "1.0 and -2.5 as little-endian binary64");
    double back[2] = {0.0, 0.0};
    DecodeF64(expected, 2, back);
    check.True("le.decode_f64", back[0] == 1.0 && back[1] == -2.5, "decodes to 1.0 and -2.5");
  }
  {
    const std::uint64_t value = 0x0102030405060708ull;
    unsigned char bytes[8];
    EncodeU64(&value, 1, bytes);
    const unsigned char expected[8] = {0x08, 0x07, 0x06, 0x05, 0x04, 0x03, 0x02, 0x01};
    check.True("le.encode_u64", std::memcmp(bytes, expected, 8) == 0, "least significant byte first");
    std::uint64_t back = 0;
    DecodeU64(expected, 1, &back);
    check.True("le.decode_u64", back == value, "decodes to the same value");
  }
  {
    const std::uint32_t value = 0x01020304u;
    unsigned char bytes[4];
    EncodeU32(&value, 1, bytes);
    const unsigned char expected[4] = {0x04, 0x03, 0x02, 0x01};
    check.True("le.encode_u32", std::memcmp(bytes, expected, 4) == 0, "least significant byte first");
    std::uint32_t back = 0;
    DecodeU32(expected, 1, &back);
    check.True("le.decode_u32", back == value, "decodes to the same value");
  }
  {
    // The byte codec is bit-exact for every pattern, including NaN payloads
    // and negative zero (content rules, not the codec, refuse non-finite data).
    bool exact = true;
    for (std::uint64_t k = 0; k < 2000; ++k) {
      const std::uint64_t bits = amhd_archive_test::KeyedU64(11, "bits", 0, k);
      const double value = FromBits(bits);
      unsigned char bytes[8];
      EncodeF64(&value, 1, bytes);
      double back = 0.0;
      DecodeF64(bytes, 1, &back);
      std::uint64_t direct = 0;
      DecodeU64(bytes, 1, &direct);
      if (amhd_archive_test::Bits(back) != bits || direct != bits) exact = false;
    }
    check.True("le.bit_exact_all_patterns", exact, "2000 keyed bit patterns survive encode/decode");
    const double special[3] = {std::numeric_limits<double>::quiet_NaN(), 1.0, std::numeric_limits<double>::infinity()};
    check.True("content.first_non_finite", FirstNonFinite(special, 3) == 0 && FirstNonFinite(special + 1, 1) == -1 &&
                                               FirstNonFinite(special + 1, 2) == 1,
               "index of the first non-finite element");
  }

  // =========================================================================
  // amhd-series-1 root metadata (C1, third bullet)
  // =========================================================================
  {
    const SeriesInfo info = GoodInfo();
    Result<Metadata> root = FormatSeriesRoot(info);
    check.Accepted("root.format", root);
    if (root.ok()) {
      // Hand-written expectation of the complete file.
      const std::string expected =
          "basis=spherical-orthonormal-1\n"
          "capabilities=fluid magnetic\n"
          "clock=synthetic\n"
          "code_revision=1dfd438\n"
          "code_tree_digest=" + std::string(kDigestB) + "\n"
          "compiler=g++ 9.4.0 -O3\n"
          "composition=unspecified\n"
          "config_digest=" + std::string(kDigestA) + "\n"
          "conversion=fixed-inertial-1\n"
          "coverage_begin_s=0\n"
          "coverage_end_s=10\n"
          "cuts=2\n"
          "dimensions=3 2\n"
          "eos=ideal-gamma-1\n"
          "frame=controlled-inertial\n"
          "gamma=1.6666666666666667\n"
          "geometry=spherical-axisymmetric\n"
          "handedness=right\n"
          "index_digest=" + std::string(kDigestA) + "\n"
          "mu0_H_m=1.2566370621199999e-06\n"
          "origin=controlled\n"
          "potential=none\n"
          "run_id=run-1\n"
          "schema=amhd-series-1\n"
          "tag_names=ejecta\n"
          "triad=1 0 0 0 1 0 0 0 1\n"
          "units=SI\n";
      check.Equal("root.exact_bytes", root.value().Format(), expected);
      Result<SeriesInfo> back = ParseSeriesRoot(root.value());
      check.True("root.parse_round_trip",
                 back.ok() && back.value().run_id == info.run_id && back.value().nr == 3 &&
                     back.value().ntheta == 2 && back.value().tag_names == info.tag_names &&
                     back.value().capabilities == info.capabilities && back.value().triad == info.triad &&
                     amhd_archive_test::Bits(back.value().gamma) == amhd_archive_test::Bits(info.gamma) &&
                     back.value().cuts == 2,
                 "every member parses back");
      // Edits of single values of the otherwise valid root.
      const auto edited = [&root](const std::string& key, const std::string& value) {
        std::string text = root.value().Format();
        const std::size_t at = text.find(key + "=");
        const std::size_t end = text.find('\n', at);
        text.replace(at, end - at, key + "=" + value);
        Result<Metadata> m = ParseMetadata(text);
        return m.ok() ? ParseSeriesRoot(m.value()) : Result<SeriesInfo>(m.error());
      };
      check.Refused("root.unknown_schema_version", edited("schema", "amhd-series-2"), Code::unsupported, {"schema"});
      check.Refused("root.unknown_units", edited("units", "cgs"), Code::unsupported, {"units"});
      check.Refused("root.unknown_geometry", edited("geometry", "cartesian-planar"), Code::unsupported, {"geometry"});
      check.Refused("root.unknown_basis", edited("basis", "cartesian-1"), Code::unsupported, {"basis"});
      check.Refused("root.left_handed", edited("handedness", "left"), Code::unsupported, {"handedness"});
      check.Refused("root.unknown_conversion", edited("conversion", "rotating-1"), Code::unsupported, {"conversion"});
      check.Refused("root.zero_cuts", edited("cuts", "0"), Code::corrupt, {"cuts"});
      check.Refused("root.padded_cuts", edited("cuts", "02"), Code::corrupt, {"padded"});
      check.Refused("root.one_dimension", edited("dimensions", "3"), Code::corrupt, {"dimensions"});
      check.Refused("root.zero_dimension", edited("dimensions", "3 0"), Code::corrupt, {"dimensions"});
      check.Refused("root.gamma_one", edited("gamma", "1"), Code::nonphysical, {"gamma"});
      check.Refused("root.gamma_nan", edited("gamma", "nan"), Code::corrupt, {"gamma"});
      check.Refused("root.mu0_negative", edited("mu0_H_m", "-1"), Code::nonphysical, {"mu0_H_m"});
      check.Refused("root.bad_digest", edited("config_digest", "abc"), Code::corrupt, {"config_digest"});
      check.Refused("root.triad_not_orthonormal", edited("triad", "1 0 0 0 1 0 0 0 1.0000000001"), Code::corrupt,
                    {"triad"});
      check.Refused("root.triad_reflection", edited("triad", "1 0 0 0 1 0 0 0 -1"), Code::corrupt, {"det"});
      check.Refused("root.triad_eight_components", edited("triad", "1 0 0 0 1 0 0 0"), Code::corrupt, {"triad"});
      check.Refused("root.triad_double_space", edited("triad", "1 0 0 0 1 0 0 0  1"), Code::corrupt, {"triad"});
      check.Refused("root.coverage_reversed", edited("coverage_end_s", "-5"), Code::corrupt, {"coverage"});
      check.Refused("root.repeated_tag", edited("tag_names", "a a"), Code::corrupt, {"repeated"});
      check.Refused("root.run_id_with_space", edited("run_id", "run 1"), Code::corrupt, {"run_id"});
      {
        // A rotated right-handed triad within tolerance is accepted.
        Result<SeriesInfo> rotated = edited("triad", "0 -1 0 1 0 0 0 0 1");
        check.Accepted("root.rotated_triad", rotated);
      }
      {
        std::string text = root.value().Format();
        text += "unknown_extra=1\n";  // sorts after "units", so only the key set is wrong
        Result<Metadata> m = ParseMetadata(text);
        check.Refused("root.unknown_key", m.ok() ? ParseSeriesRoot(m.value()) : Result<SeriesInfo>(m.error()),
                      Code::corrupt, {"unknown key", "unknown_extra"});
      }
      {
        std::string text = root.value().Format();
        const std::size_t at = text.find("gamma=");
        text.erase(at, text.find('\n', at) - at + 1);
        Result<Metadata> m = ParseMetadata(text);
        check.Refused("root.missing_key", m.ok() ? ParseSeriesRoot(m.value()) : Result<SeriesInfo>(m.error()),
                      Code::corrupt, {"required key", "gamma"});
      }
      {
        std::string text = root.value().Format();
        const std::size_t at = text.find("schema=");
        text.erase(at, text.find('\n', at) - at + 1);
        Result<Metadata> m = ParseMetadata(text);
        check.Refused("root.missing_schema", m.ok() ? ParseSeriesRoot(m.value()) : Result<SeriesInfo>(m.error()),
                      Code::corrupt, {"schema", "missing"});
      }
    }
    SeriesInfo bad = info;
    bad.gamma = std::numeric_limits<double>::quiet_NaN();
    check.Refused("root.format_refuses_nan", FormatSeriesRoot(bad), Code::nonphysical, {"gamma"});
  }

  // =========================================================================
  // Cuts (C2) and their lineage (E4)
  // =========================================================================
  {
    const CutInfo cut = GoodCut(1);
    Result<Metadata> m = FormatCutMetadata(cut, 2);
    check.Accepted("cut.format", m);
    if (m.ok()) {
      const std::string expected =
          "accepted_steps=5\n"
          "capability_mask=3\n"
          "cfl=0.34999999999999998\n"
          "dt_s=0.5\n"
          "elapsed_s=10\n"
          "fallbacks_total=1\n"
          "generation=8\n"
          "grid_digest=" + std::string(kDigestB) + "\n"
          "max_div_b_residual=0\n"
          "min_p_Pa=9.9999999999999995e-08\n"
          "min_rho_kg_m3=1e-14\n"
          "ordinal=1\n"
          "origin=controlled\n"
          "predecessor_digest=" + std::string(kDigestA) + "\n"
          "rejections_total=1\n"
          "scope=full\n";
      check.Equal("cut.exact_bytes", m.value().Format(), expected);
      Result<CutInfo> back = ParseCutMetadata(m.value(), 2);
      check.True("cut.parse_round_trip",
                 back.ok() && back.value().ordinal == 1 && back.value().generation == 8 &&
                     back.value().accepted_steps == 5 && back.value().capability_mask == 3 &&
                     amhd_archive_test::Bits(back.value().cfl) == amhd_archive_test::Bits(0.35) &&
                     back.value().predecessor_digest == kDigestA && back.value().scope == "full",
                 "every member parses back");
      check.Refused("cut.mask_beyond_capability_list", ParseCutMetadata(m.value(), 1), Code::corrupt,
                    {"capability_mask"});
    }
    CutInfo bad = cut;
    bad.min_rho_kg_m3 = 0.0;
    check.Refused("cut.nonpositive_density", FormatCutMetadata(bad, 2), Code::nonphysical, {"min_rho_kg_m3"});
    bad = cut;
    bad.min_p_Pa = -1.0;
    check.Refused("cut.negative_pressure", FormatCutMetadata(bad, 2), Code::nonphysical, {"min_p_Pa"});
    bad = cut;
    bad.elapsed_s = std::numeric_limits<double>::infinity();
    check.Refused("cut.infinite_time", FormatCutMetadata(bad, 2), Code::corrupt, {"elapsed_s"});
    bad = cut;
    bad.dt_s = -0.5;
    check.Refused("cut.negative_timestep", FormatCutMetadata(bad, 2), Code::nonphysical, {"dt_s"});

    const CutInfo first = GoodCut(0);
    check.Accepted("lineage.first_cut", ValidateFirstCut(first));
    CutInfo wrong_first = first;
    wrong_first.predecessor_digest = kDigestA;
    check.Refused("lineage.first_cut_with_predecessor", ValidateFirstCut(wrong_first), Code::generation_conflict,
                  {"zero digest"});
    wrong_first = first;
    wrong_first.ordinal = 1;
    check.Refused("lineage.first_cut_ordinal", ValidateFirstCut(wrong_first), Code::generation_conflict, {"ordinal"});

    check.Accepted("lineage.succession", ValidateCutSuccession(first, kDigestA, cut));
    const auto broken = [&](void (*edit)(CutInfo*)) {
      CutInfo next = cut;
      edit(&next);
      return ValidateCutSuccession(first, kDigestA, next);
    };
    check.Refused("lineage.broken_predecessor_digest",
                  broken([](CutInfo* c) { c->predecessor_digest = kDigestB; }), Code::generation_conflict,
                  {"predecessor digest"});
    check.Refused("lineage.ordinal_gap", broken([](CutInfo* c) { c->ordinal = 2; }), Code::generation_conflict,
                  {"consecutive"});
    check.Refused("lineage.time_not_increasing", broken([](CutInfo* c) { c->elapsed_s = 0.0; }),
                  Code::generation_conflict, {"elapsed time"});
    check.Refused("lineage.time_decreasing", broken([](CutInfo* c) { c->elapsed_s = -1.0; }),
                  Code::generation_conflict, {"elapsed time"});
    check.Refused("lineage.stale_generation", broken([](CutInfo* c) { c->generation = 6; }),
                  Code::generation_conflict, {"generation"});
    check.Refused("lineage.rejected_state_same_generation", broken([](CutInfo* c) { c->generation = 7; }),
                  Code::generation_conflict, {"generation"});
    check.Refused("lineage.steps_not_increasing", broken([](CutInfo* c) { c->accepted_steps = 0; }),
                  Code::generation_conflict, {"accepted step"});
    check.Refused("lineage.other_grid", broken([](CutInfo* c) { c->grid_digest = kDigestA; }),
                  Code::generation_conflict, {"grid"});
    check.Refused("lineage.other_origin", broken([](CutInfo* c) { c->origin = "elsewhere"; }),
                  Code::generation_conflict, {"origin"});
    check.Refused("lineage.rejection_count_decreases",
                  ValidateCutSuccession(cut, kDigestA, [&]() {
                    CutInfo next = GoodCut(2);
                    next.rejections_total = 0;
                    return next;
                  }()),
                  Code::generation_conflict, {"cumulative"});
  }

  // =========================================================================
  // Normative inventory (C2 table, A2 shapes)
  // =========================================================================
  {
    const SeriesInfo info = GoodInfo();
    const std::vector<RecordRule> rules = CutRecordRules(info);
    const auto rule_of = [&rules](const std::string& file) -> const RecordRule* {
      for (const RecordRule& rule : rules) {
        if (rule.file_name == file) return &rule;
      }
      return nullptr;
    };
    const auto shape_is = [&](const char* file, std::vector<std::uint64_t> shape, const char* unit, DType dtype) {
      const RecordRule* rule = rule_of(file);
      return rule != nullptr && rule->shape == shape && rule->unit == unit && rule->dtype == dtype;
    };
    // A2 table: Nr x Ntheta cells, (Nr+1) x Ntheta radial faces, Nr x
    // (Ntheta+1) angular faces; C2: trailing 3 for vectors; u8/u8/u32 masks.
    check.True("rules.cell_arrays",
               shape_is("mass.bin", {3, 2}, "kg", DType::f64) && shape_is("pr.bin", {3, 2}, "kg.m/s", DType::f64) &&
                   shape_is("ptheta.bin", {3, 2}, "kg.m/s", DType::f64) &&
                   shape_is("lz.bin", {3, 2}, "kg.m2/s", DType::f64) && shape_is("etot.bin", {3, 2}, "J", DType::f64) &&
                   shape_is("flux_phi.bin", {3, 2}, "Wb", DType::f64) &&
                   shape_is("tag_mass_0.bin", {3, 2}, "kg", DType::f64),
               "cell-shaped sources of truth with their SI units");
    check.True("rules.face_arrays", shape_is("flux_r.bin", {4, 2}, "Wb", DType::f64) &&
                                        shape_is("flux_theta.bin", {3, 3}, "Wb", DType::f64),
               "flux_r (Nr+1) x Ntheta, flux_theta Nr x (Ntheta+1)");
    check.True("rules.vector_caches", shape_is("v.bin", {3, 2, 3}, "m/s", DType::f64) &&
                                          shape_is("B.bin", {3, 2, 3}, "T", DType::f64),
               "trailing 3 for vectors");
    check.True("rules.scalar_caches",
               shape_is("rho.bin", {3, 2}, "kg/m3", DType::f64) && shape_is("p.bin", {3, 2}, "Pa", DType::f64) &&
                   shape_is("div_v.bin", {3, 2}, "1/s", DType::f64) && shape_is("heat.bin", {3, 2}, "W/m3", DType::f64) &&
                   shape_is("div_B.bin", {3, 2}, "T/m", DType::f64),
               "cell-shaped caches with their SI units");
    check.True("rules.masks", shape_is("region.bin", {3, 2}, "1", DType::u8) &&
                                  shape_is("valid.bin", {3, 2}, "1", DType::u8) &&
                                  shape_is("flags.bin", {3, 2}, "1", DType::u32),
               "region u8, valid u8, flags u32");
    check.True("rules.caches_optional_sources_required",
               rule_of("rho.bin") != nullptr && !rule_of("rho.bin")->required && rule_of("mass.bin")->required &&
                   rule_of("ledger.tsv")->required && rule_of("epoch.txt")->required && rule_of("tag_mass_1.bin") == nullptr,
               "caches optional; sources, masks, ledger and epoch.txt required; one tag array per tag");
    const std::vector<RecordRule> grid = GridRecordRules(info);
    check.True("rules.grid", grid.size() == 2 && grid[0].file_name == "grid/r_face_m.bin" &&
                                 grid[0].shape == std::vector<std::uint64_t>{4} && grid[0].unit == "m" &&
                                 grid[1].file_name == "grid/theta_face_rad.bin" &&
                                 grid[1].shape == std::vector<std::uint64_t>{3} && grid[1].unit == "rad",
               "r_face_m (Nr+1) m, theta_face_rad (Ntheta+1) rad");

    const std::vector<IndexRow> good = GoodInventory(info);
    Result<SeriesLayout> layout = ValidateSeriesInventory(good, info);
    check.Accepted("inventory.good", layout);
    if (layout.ok()) {
      check.True("inventory.layout", layout.value().cuts.size() == 2 &&
                                         good[layout.value().cuts[1].epoch_row].path == "epochs/0000000001/epoch.txt" &&
                                         good[layout.value().config_row].path == "config.txt",
                 "cut rows and epoch rows located");
    }
    const auto without = [&good](const std::string& path) {
      std::vector<IndexRow> rows;
      for (const IndexRow& row : good) {
        if (row.path != path) rows.push_back(row);
      }
      return rows;
    };
    const auto with_edit = [&good](const std::string& path, void (*edit)(IndexRow*)) {
      std::vector<IndexRow> rows = good;
      for (IndexRow& row : rows) {
        if (row.path == path) edit(&row);
      }
      return rows;
    };
    check.Refused("inventory.missing_required_array",
                  ValidateSeriesInventory(without("epochs/0000000001/mass.bin"), info), Code::corrupt,
                  {"epochs/0000000001/mass.bin", "missing"});
    check.Refused("inventory.missing_epoch_txt",
                  ValidateSeriesInventory(without("epochs/0000000000/epoch.txt"), info), Code::corrupt,
                  {"epoch.txt", "missing"});
    check.Refused("inventory.missing_ledger", ValidateSeriesInventory(without("epochs/0000000000/ledger.tsv"), info),
                  Code::corrupt, {"ledger.tsv", "missing"});
    check.Refused("inventory.missing_tag_array",
                  ValidateSeriesInventory(without("epochs/0000000000/tag_mass_0.bin"), info), Code::corrupt,
                  {"tag_mass_0.bin"});
    check.Refused("inventory.missing_config", ValidateSeriesInventory(without("config.txt"), info), Code::corrupt,
                  {"config.txt"});
    check.Refused("inventory.missing_grid", ValidateSeriesInventory(without("grid/r_face_m.bin"), info),
                  Code::corrupt, {"grid/r_face_m.bin"});
    check.Refused("inventory.wrong_shape",
                  ValidateSeriesInventory(with_edit("epochs/0000000000/mass.bin",
                                                    [](IndexRow* r) { r->shape = {2, 3}; }), info),
                  Code::corrupt, {"mass.bin", "shape 3,2"});
    check.Refused("inventory.wrong_dtype",
                  ValidateSeriesInventory(with_edit("epochs/0000000000/mass.bin",
                                                    [](IndexRow* r) { r->dtype = DType::u64; }), info),
                  Code::corrupt, {"mass.bin", "f64"});
    check.Refused("inventory.wrong_unit",
                  ValidateSeriesInventory(with_edit("epochs/0000000000/mass.bin", [](IndexRow* r) { r->unit = "g"; }),
                                          info),
                  Code::corrupt, {"mass.bin", "unit kg"});
    check.Refused("inventory.wrong_face_shape",
                  ValidateSeriesInventory(with_edit("epochs/0000000000/flux_r.bin",
                                                    [](IndexRow* r) { r->shape = {3, 2}; r->bytes = 48; }), info),
                  Code::corrupt, {"flux_r.bin", "shape 4,2"});
    {
      std::vector<IndexRow> rows = good;
      IndexRow extra = rows[1];
      extra.path = "epochs/0000000000/secret.bin";
      rows.push_back(extra);
      std::sort(rows.begin(), rows.end(), [](const IndexRow& a, const IndexRow& b) { return a.path < b.path; });
      check.Refused("inventory.undefined_record", ValidateSeriesInventory(rows, info), Code::corrupt,
                    {"secret.bin", "not defined"});
      rows = good;
      extra.path = "notes/readme.bin";
      rows.push_back(extra);
      check.Refused("inventory.undefined_directory", ValidateSeriesInventory(rows, info), Code::corrupt,
                    {"notes/readme.bin"});
      rows = good;
      extra.path = "epochs/0000000007/mass.bin";
      rows.push_back(extra);
      check.Refused("inventory.cut_beyond_count", ValidateSeriesInventory(rows, info), Code::corrupt, {"cut 7"});
      rows = good;
      extra.path = "epochs/1/mass.bin";
      rows.push_back(extra);
      check.Refused("inventory.unpadded_cut_directory", ValidateSeriesInventory(rows, info), Code::corrupt,
                    {"epochs/NNNNNNNNNN"});
    }
    {
      SeriesInfo three = info;
      three.cuts = 3;
      check.Refused("inventory.fewer_cuts_than_declared", ValidateSeriesInventory(good, three), Code::corrupt,
                    {"cut 2", "missing"});
      SeriesInfo one = info;
      one.cuts = 1;
      check.Refused("inventory.more_cuts_than_declared", ValidateSeriesInventory(good, one), Code::corrupt,
                    {"cut 1"});
    }
  }

  // =========================================================================
  // Content rules
  // =========================================================================
  {
    const std::vector<std::uint8_t> region_ok = {0, 1, 2, 3, 4, 5}, region_bad = {0, 6};
    const std::vector<std::uint8_t> valid_ok = {0, 1, 1}, valid_bad = {1, 2};
    check.Accepted("content.region_codes", ValidateSeriesArrayContent("region.bin", DType::u8, region_ok.data(), 6));
    check.Refused("content.region_code_6", ValidateSeriesArrayContent("region.bin", DType::u8, region_bad.data(), 2),
                  Code::corrupt, {"region.bin", "code 6"});
    check.Accepted("content.valid_mask", ValidateSeriesArrayContent("valid.bin", DType::u8, valid_ok.data(), 3));
    check.Refused("content.valid_mask_2", ValidateSeriesArrayContent("valid.bin", DType::u8, valid_bad.data(), 2),
                  Code::corrupt, {"valid.bin", "code 2"});
    const std::vector<double> finite = {1.0, -2.0}, with_nan = {1.0, std::numeric_limits<double>::quiet_NaN()};
    const std::vector<double> with_inf = {std::numeric_limits<double>::infinity()};
    check.Accepted("content.finite", ValidateSeriesArrayContent("mass.bin", DType::f64, finite.data(), 2));
    check.Refused("content.nan", ValidateSeriesArrayContent("mass.bin", DType::f64, with_nan.data(), 2),
                  Code::nonphysical, {"mass.bin", "element 1"});
    check.Refused("content.infinity", ValidateSeriesArrayContent("etot.bin", DType::f64, with_inf.data(), 1),
                  Code::nonphysical, {"etot.bin", "element 0"});

    check.Accepted("grid.good", ValidateGridCoordinates({1.0, 2.0, 4.0}, {0.0, 1.0, kPi}));
    check.Refused("grid.radius_not_increasing", ValidateGridCoordinates({1.0, 1.0, 4.0}, {0.0, 1.0}),
                  Code::nonphysical, {"r_face_m", "strictly increasing"});
    check.Refused("grid.radius_decreasing", ValidateGridCoordinates({2.0, 1.0}, {0.0, 1.0}), Code::nonphysical,
                  {"r_face_m"});
    check.Refused("grid.radius_zero", ValidateGridCoordinates({0.0, 1.0}, {0.0, 1.0}), Code::nonphysical,
                  {"positive radius"});
    check.Refused("grid.radius_nan", ValidateGridCoordinates({1.0, std::numeric_limits<double>::quiet_NaN()}, {0.0, 1.0}),
                  Code::nonphysical, {"r_face_m"});
    check.Refused("grid.theta_negative", ValidateGridCoordinates({1.0, 2.0}, {-0.1, 1.0}), Code::nonphysical,
                  {"theta_face_rad"});
    check.Refused("grid.theta_beyond_pi", ValidateGridCoordinates({1.0, 2.0}, {0.0, 3.2}), Code::nonphysical,
                  {"[0, pi]"});
    check.Refused("grid.theta_not_increasing", ValidateGridCoordinates({1.0, 2.0}, {0.5, 0.5}), Code::nonphysical,
                  {"strictly increasing"});
  }

  // Context wrapper: what, problem and where (C3 "Every failure carries ...").
  {
    Where where;
    where.file = "epochs/0000000003/mass.bin";
    where.record = "mass.bin";
    where.cut = 3;
    const Error e = MakeArchiveError(Code::corrupt, "op", "read mass", "bad hash", where);
    check.Equal("error.context_text", e.detail,
                "requested: read mass; problem: bad hash; file: epochs/0000000003/mass.bin; record: mass.bin; cut: 3");
  }

  return check.Finish("amhd-test-archive-codec");
}
