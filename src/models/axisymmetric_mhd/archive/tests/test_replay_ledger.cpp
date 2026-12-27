// tests/test_replay_ledger.cpp -- amhd-inspect --replay-ledger driven as a
// program: the independent replay of the conservation ledger (table revision
// `amhd-ledger-1`) from a sealed archive alone.
//
//   amhd-test-archive-replay-ledger --scratch <directory> --inspect <amhd-inspect>
//
// Every archive of this test is a FORMAT FIXTURE written through the
// production writer.  Its arrays are the keyed values of fixture_values.hpp
// and its ledger is built HERE so that it closes by construction: the term
// `source` of every block is chosen so that finish - start equals the sum of
// the transfer terms.  Nothing in it is a solution of the MHD equations, and
// a small closure of such a fixture says nothing about any solver.
//
// What is checked
//   * a consistent series (four cuts, one tag, effective and raw ledger, a
//     sector, nonzero transfers): exit 0, the report, closures and inventory
//     disagreements at rounding level (bounds derived below, not measured);
//   * the quotients themselves: three arrays are changed without the ledger
//     and every reported closure and inventory disagreement is compared with
//     a reference evaluated here in extended precision (long double, plain
//     summation) -- another method than the tool's compensated binary64
//     summation;
//   * the compensation: the sum of an ill-conditioned array is exact;
//   * the gate --max-ledger-closure: exit 1 above the limit, report still
//     written with the measured values; exit 0 below it;
//   * malformed and incomplete tables, sums beyond binary64: exit 1, the
//     error class and a message that names the cut and the defect;
//   * what is optional (sector, raw ledger, tags), the quotients 0/0 and
//     x/0, a series of one cut;
//   * usage errors: exit 2;
//   * the archive is never modified and a report is never overwritten.
//
// The reference shares with the tool only the definition of the quotients
// (replay_ledger.hpp); it includes no header of the tool.
#include <cctype>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/reader.hpp"
#include "amps_mhd/writer.hpp"
#include "fixture_writer.hpp"
#include "test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::Archive;
using namespace amhd_archive_test;

namespace {

// ---------------------------------------------------------------------------
// A small strict JSON reader (RFC 8259) that keeps the values, so that the
// members of the report can be compared as numbers.
// ---------------------------------------------------------------------------
struct JsonValue {
  enum class Type { null, boolean, number, string, array, object };
  Type type = Type::null;
  bool boolean = false;
  double number = 0.0;
  std::string text;                                        // string value, or the number as written
  std::vector<JsonValue> items;                            // array elements
  std::vector<std::pair<std::string, JsonValue>> members;  // object members, in file order

  // Member `key` of an object; a null value when absent or not an object, so
  // that lookups can be chained without checks.
  const JsonValue& operator[](const std::string& key) const {
    static const JsonValue missing;
    for (const auto& member : members) {
      if (member.first == key) return member.second;
    }
    return missing;
  }
  bool IsNull() const { return type == Type::null; }
  bool IsNumber() const { return type == Type::number; }
  bool Has(const std::string& key) const {
    for (const auto& member : members) {
      if (member.first == key) return true;
    }
    return false;
  }
};

class JsonReader {
 public:
  explicit JsonReader(const std::string& text) : s_(text) {}

  // True when the text is exactly one JSON value (surrounding blanks allowed).
  bool Document(JsonValue* out) {
    if (!Value(out, 0)) return false;
    Space();
    return i_ == s_.size();
  }

 private:
  void Space() {
    while (i_ < s_.size() && (s_[i_] == ' ' || s_[i_] == '\n' || s_[i_] == '\t' || s_[i_] == '\r')) ++i_;
  }
  bool Literal(const char* word) {
    const std::string w = word;
    if (s_.compare(i_, w.size(), w) != 0) return false;
    i_ += w.size();
    return true;
  }
  bool String(std::string* out) {
    if (i_ >= s_.size() || s_[i_] != '"') return false;
    ++i_;
    out->clear();
    while (i_ < s_.size() && s_[i_] != '"') {
      const unsigned char c = static_cast<unsigned char>(s_[i_]);
      if (c < 0x20) return false;
      if (c != '\\') {
        out->push_back(static_cast<char>(c));
        ++i_;
        continue;
      }
      ++i_;
      if (i_ >= s_.size()) return false;
      const char e = s_[i_];
      if (e == 'u') {
        unsigned code = 0;
        for (int k = 0; k < 4; ++k) {
          ++i_;
          if (i_ >= s_.size() || std::isxdigit(static_cast<unsigned char>(s_[i_])) == 0) return false;
          const char h = s_[i_];
          code = code * 16 + static_cast<unsigned>(h <= '9' ? h - '0' : (h | 0x20) - 'a' + 10);
        }
        // The tool escapes control characters only; anything else is kept as
        // a question mark (no report member of this test needs it).
        out->push_back(code < 0x80 ? static_cast<char>(code) : '?');
      } else {
        const std::string from = "\"\\/bfnrt", to = "\"\\/\b\f\n\r\t";
        const std::size_t at = from.find(e);
        if (at == std::string::npos) return false;
        out->push_back(to[at]);
      }
      ++i_;
    }
    if (i_ >= s_.size()) return false;
    ++i_;
    return true;
  }
  bool Digits() {
    const std::size_t start = i_;
    while (i_ < s_.size() && std::isdigit(static_cast<unsigned char>(s_[i_])) != 0) ++i_;
    return i_ > start;
  }
  bool Number(JsonValue* out) {
    const std::size_t start = i_;
    if (i_ < s_.size() && s_[i_] == '-') ++i_;
    if (i_ < s_.size() && s_[i_] == '0') {
      ++i_;
    } else if (!Digits()) {
      return false;
    }
    if (i_ < s_.size() && s_[i_] == '.') {
      ++i_;
      if (!Digits()) return false;
    }
    if (i_ < s_.size() && (s_[i_] == 'e' || s_[i_] == 'E')) {
      ++i_;
      if (i_ < s_.size() && (s_[i_] == '+' || s_[i_] == '-')) ++i_;
      if (!Digits()) return false;
    }
    out->type = JsonValue::Type::number;
    out->text = s_.substr(start, i_ - start);
    out->number = std::strtod(out->text.c_str(), nullptr);  // "C" locale: the test never sets another
    return true;
  }
  bool Value(JsonValue* out, int depth) {
    if (depth > 32) return false;
    Space();
    if (i_ >= s_.size()) return false;
    if (s_[i_] == '{') {
      ++i_;
      out->type = JsonValue::Type::object;
      Space();
      if (i_ < s_.size() && s_[i_] == '}') {
        ++i_;
        return true;
      }
      for (;;) {
        Space();
        std::string key;
        if (!String(&key)) return false;
        Space();
        if (i_ >= s_.size() || s_[i_] != ':') return false;
        ++i_;
        JsonValue member;
        if (!Value(&member, depth + 1)) return false;
        out->members.emplace_back(key, member);
        Space();
        if (i_ < s_.size() && s_[i_] == ',') {
          ++i_;
          continue;
        }
        if (i_ < s_.size() && s_[i_] == '}') {
          ++i_;
          return true;
        }
        return false;
      }
    }
    if (s_[i_] == '[') {
      ++i_;
      out->type = JsonValue::Type::array;
      Space();
      if (i_ < s_.size() && s_[i_] == ']') {
        ++i_;
        return true;
      }
      for (;;) {
        JsonValue item;
        if (!Value(&item, depth + 1)) return false;
        out->items.push_back(item);
        Space();
        if (i_ < s_.size() && s_[i_] == ',') {
          ++i_;
          continue;
        }
        if (i_ < s_.size() && s_[i_] == ']') {
          ++i_;
          return true;
        }
        return false;
      }
    }
    if (s_[i_] == '"') {
      out->type = JsonValue::Type::string;
      return String(&out->text);
    }
    if (Literal("true")) {
      out->type = JsonValue::Type::boolean;
      out->boolean = true;
      return true;
    }
    if (Literal("false")) {
      out->type = JsonValue::Type::boolean;
      out->boolean = false;
      return true;
    }
    if (Literal("null")) return true;
    return Number(out);
  }

  const std::string& s_;
  std::size_t i_ = 0;
};

// Parse a report file; `*ok` says whether it is one well-formed JSON object.
JsonValue ReadReport(const std::string& path, bool* ok) {
  const std::string text = ReadFile(path);
  JsonValue value;
  *ok = JsonReader(text).Document(&value) && value.type == JsonValue::Type::object;
  return value;
}

bool Has(const std::string& text, const std::string& needle) { return text.find(needle) != std::string::npos; }

// ---------------------------------------------------------------------------
// The ledger fixture
// ---------------------------------------------------------------------------
// Header of revision amhd-ledger-1, written here independently of the tool.
const char* const kHeader = "revision\tledger\tregion\tquantity\tunit\tt_start_s\tt_finish_s\tterm\tvalue\n";
enum Field : std::size_t { kRevision, kLedger, kRegion, kQuantity, kUnit, kTStart, kTFinish, kTerm, kValue };
using Row = std::vector<std::string>;  // the nine fields of one row, as text

// A replayed quantity, the array it is summed from and its unit token.
struct QuantitySpec {
  std::string quantity;
  std::string array;
  std::string unit;
};

std::vector<QuantitySpec> Quantities(const FixtureSpec& s) {
  std::vector<QuantitySpec> q = {{"mass", "mass", "kg"},       {"pr", "pr", "kg.m/s"}, {"ptheta", "ptheta", "kg.m/s"},
                                 {"lz", "lz", "kg.m2/s"},      {"etot", "etot", "J"},  {"flux_phi", "flux_phi", "Wb"}};
  for (std::size_t t = 0; t < s.tags.size(); ++t) {
    q.push_back({"tag_" + std::to_string(t), "tag_mass_" + std::to_string(t), "kg"});
  }
  return q;
}

// One series of this test: the keyed fixture arrays, a ledger that closes,
// and the defects applied to it.
struct LedgerSeries {
  FixtureSpec spec;
  std::uint64_t sector_cells = 2;   // angular cells of the sector (j below it)
  bool sector_key = true;           // write run_sector_cells to config.txt
  std::string sector_key_text;      // if not empty: the value written instead of sector_cells
  bool raw_ledger = true;           // write the raw domain blocks
  bool sector_rows = true;          // write the effective sector blocks
  bool other_table = false;         // write the structure-only table of fixture_values.hpp instead
  // Defect: called for the rows of every cut after the consistent ledger was built.
  std::function<void(std::uint64_t cut, std::vector<Row>* rows)> edit_rows;
  // Defect: called for every summed array of every cut AFTER the ledger was
  // built from the unchanged (booked) values; what it leaves is stored.
  std::function<void(std::uint64_t cut, const std::string& array, std::vector<double>* values)> edit_stored;
  // If not empty: this array is identically zero in every cut and is booked
  // as such (inventories and every transfer term 0), the 0/0 case.
  std::string zero_array;
};

LedgerSeries BaseSeries(const std::string& run_id, std::size_t cuts) {
  LedgerSeries ls;
  ls.spec.run_id = run_id;
  ls.spec.nr = 4;
  ls.spec.ntheta = 3;
  ls.spec.tags = {"ejecta"};
  const double times[] = {0.0, 10.0, 25.0, 40.0};
  ls.spec.elapsed_s.assign(times, times + cuts);
  ls.spec.capability_masks.assign(cuts, 7);
  ls.spec.caches.assign(cuts, false);
  ls.spec.tracks = false;
  return ls;
}

// The values the fixture "books": the keyed array without any defect.
std::vector<double> Booked(const LedgerSeries& ls, std::uint64_t cut, const std::string& array) {
  std::vector<double> values = FixtureF64(ls.spec, cut, array);
  if (array == ls.zero_array) values.assign(values.size(), 0.0);
  return values;
}
// The values that are stored in the archive.
std::vector<double> Stored(const LedgerSeries& ls, std::uint64_t cut, const std::string& array) {
  std::vector<double> values = Booked(ls, cut, array);
  if (ls.edit_stored) ls.edit_stored(cut, array, &values);
  return values;
}

// Reference sums in extended precision, plain left-to-right summation: S and
// A over the cells with angular index below `angular_cells` (Ntheta = all).
struct LongSums {
  long double sum = 0.0L;
  long double abs = 0.0L;
};
LongSums SumLong(const std::vector<double>& values, std::uint64_t ntheta, std::uint64_t angular_cells) {
  LongSums out;
  for (std::size_t k = 0; k < values.size(); ++k) {
    if (k % ntheta >= angular_cells) continue;
    out.sum += static_cast<long double>(values[k]);
    out.abs += std::fabs(static_cast<long double>(values[k]));
  }
  return out;
}

// One block of the consistent ledger, kept for the reference evaluation.
struct BookedBlock {
  std::string ledger, region, quantity, array;
  std::uint64_t cut = 0;
  std::vector<double> transfers;  // the transfer terms as written
};

struct BuiltLedger {
  std::vector<std::vector<Row>> rows;  // per cut, before any defect
  std::vector<BookedBlock> blocks;
};

Row MakeRow(const std::string& ledger, const std::string& region, const std::string& quantity,
            const std::string& unit, double t_start, double t_finish, const std::string& term, double value) {
  return Row{"amhd-ledger-1", ledger, region, quantity, unit, Num(t_start), Num(t_finish), term, Num(value)};
}

// Build the consistent ledger of every cut from the booked arrays.
BuiltLedger BuildLedger(const LedgerSeries& ls) {
  const FixtureSpec& s = ls.spec;
  BuiltLedger built;
  built.rows.resize(s.cuts());
  // Running totals per block, as a producer would keep them.
  std::map<std::string, std::pair<long double, long double>> cumulative;
  struct Kind {
    const char* ledger;
    const char* region;
    bool sector;
    bool written;
  };
  const Kind kinds[] = {{"effective", "domain", false, true},
                        {"effective", "sector", true, ls.sector_rows},
                        {"raw", "domain", false, ls.raw_ledger}};
  for (std::uint64_t c = 0; c < s.cuts(); ++c) {
    const double t1 = s.elapsed_s[c];
    const double t0 = c == 0 ? t1 : s.elapsed_s[c - 1];
    std::vector<Row>& rows = built.rows[c];
    for (const Kind& kind : kinds) {
      if (!kind.written) continue;
      const std::uint64_t angular = kind.sector ? ls.sector_cells : s.ntheta;
      for (const QuantitySpec& q : Quantities(s)) {
        const std::string label = std::string("ledger/") + kind.ledger + "/" + kind.region + "/" + q.quantity;
        // Keyed transfer value in [-2, 2); nothing crosses into an array
        // that is identically zero.
        const bool zero = q.array == ls.zero_array;
        const auto keyed = [&](std::uint64_t n) {
          return zero ? 0.0 : 4.0 * (Unit(KeyedU64(s.key, label, c, n)) - 0.5);
        };
        const double finish = static_cast<double>(SumLong(Booked(ls, c, q.array), s.ntheta, angular).sum);
        const double start =
            c == 0 ? finish : static_cast<double>(SumLong(Booked(ls, c - 1, q.array), s.ntheta, angular).sum);
        // Transfer terms in table order; `source` closes the block.  The
        // effective domain ledger has no equilibrium term (it is zero), the
        // other two have one.
        std::vector<std::pair<std::string, double>> terms;
        if (kind.sector) {
          terms = {{"boundary", keyed(0)}};
        } else {
          terms = {{"inflow_inner", keyed(0)}, {"inflow_outer", keyed(1)}, {"inflow_lower", keyed(2)},
                   {"inflow_upper", keyed(3)}};
        }
        const double equilibrium = std::string(kind.ledger) == "effective" && !kind.sector ? 0.0 : keyed(4);
        long double others = static_cast<long double>(equilibrium);
        for (const auto& term : terms) others += static_cast<long double>(term.second);
        const long double change = static_cast<long double>(finish) - static_cast<long double>(start);
        const double source = static_cast<double>(change - others);
        terms.push_back({"source", source});
        terms.push_back({"equilibrium", equilibrium});
        long double residual = change - others - static_cast<long double>(source);
        long double scale = std::fabs(static_cast<long double>(finish)) + std::fabs(static_cast<long double>(start));
        if (c == 0) {
          // Zero-length interval: nothing is transferred.
          for (auto& term : terms) term.second = 0.0;
          residual = 0.0L;
          scale = 0.0L;
        }
        for (const auto& term : terms) scale += std::fabs(static_cast<long double>(term.second));
        std::pair<long double, long double>& total = cumulative[label];
        total.first += residual;
        total.second += scale;

        BookedBlock block;
        block.ledger = kind.ledger;
        block.region = kind.region;
        block.quantity = q.quantity;
        block.array = q.array;
        block.cut = c;
        rows.push_back(MakeRow(kind.ledger, kind.region, q.quantity, q.unit, t0, t1, "start", start));
        rows.push_back(MakeRow(kind.ledger, kind.region, q.quantity, q.unit, t0, t1, "finish", finish));
        for (const auto& term : terms) {
          rows.push_back(MakeRow(kind.ledger, kind.region, q.quantity, q.unit, t0, t1, term.first, term.second));
          block.transfers.push_back(term.second);
        }
        rows.push_back(MakeRow(kind.ledger, kind.region, q.quantity, q.unit, t0, t1, "residual",
                               static_cast<double>(residual)));
        rows.push_back(MakeRow(kind.ledger, kind.region, q.quantity, q.unit, t0, t1, "cumulative_residual",
                               static_cast<double>(total.first)));
        rows.push_back(MakeRow(kind.ledger, kind.region, q.quantity, q.unit, t0, t1, "cumulative_scale",
                               static_cast<double>(total.second)));
        built.blocks.push_back(block);
      }
    }
    // The rows that the replay only counts.
    rows.push_back(MakeRow("effective", "domain", "heating", "J", t0, t1, "booked",
                           c == 0 ? 0.0 : Unit(KeyedU64(s.key, "ledger/heating", c, 0))));
    rows.push_back(MakeRow("effective", "domain", "magnetic_flux_imbalance", "1", t0, t1, "max_relative", 0.0));
    rows.push_back(MakeRow("effective", "domain", "magnetic_flux_imbalance", "1", t0, t1, "max_drift", 0.0));
  }
  return built;
}

std::string FormatRows(const std::vector<Row>& rows) {
  std::string text = kHeader;
  for (const Row& row : rows) {
    for (std::size_t f = 0; f < row.size(); ++f) text += (f == 0 ? "" : "\t") + row[f];
    text += "\n";
  }
  return text;
}

// Index of the row (ledger, region, quantity, term); rows->size() if absent.
std::size_t FindRow(const std::vector<Row>& rows, const std::string& ledger, const std::string& region,
                    const std::string& quantity, const std::string& term) {
  std::size_t n = 0;
  while (n < rows.size() && !(rows[n][kLedger] == ledger && rows[n][kRegion] == region &&
                              rows[n][kQuantity] == quantity && rows[n][kTerm] == term)) {
    ++n;
  }
  return n;
}

// Remove the row (ledger, region, quantity, term), if there is one.
void EraseRow(std::vector<Row>* rows, const std::string& ledger, const std::string& region,
              const std::string& quantity, const std::string& term) {
  const std::size_t n = FindRow(*rows, ledger, region, quantity, term);
  if (n < rows->size()) rows->erase(rows->begin() + static_cast<std::ptrdiff_t>(n));
}

// config.txt of the series: the fixture configuration plus run_sector_cells.
std::string ConfigText(const LedgerSeries& ls) {
  Metadata config = ParseMetadata(FixtureConfig(ls.spec)).value();
  if (ls.sector_key) {
    const std::string value = ls.sector_key_text.empty() ? std::to_string(ls.sector_cells) : ls.sector_key_text;
    if (!config.Set("run_sector_cells", value).ok()) return std::string();
  }
  return config.Format();
}

// Write and publish the series through the production writer; returns the
// identity.  `built` receives the consistent ledger (before the defects).
Result<std::string> WriteLedgerSeries(const std::string& directory, const LedgerSeries& ls, BuiltLedger* built) {
  const FixtureSpec& s = ls.spec;
  *built = BuildLedger(ls);
  Result<SeriesWriter> writer =
      SeriesWriter::Create(directory, FixtureHeader(s), ConfigText(ls), FixtureRFace(s), FixtureThetaFace(s));
  if (!writer.ok()) return writer.error();
  for (std::uint64_t c = 0; c < s.cuts(); ++c) {
    FixtureCutStorage storage;
    const std::vector<ArrayRef> arrays = FixtureCutArrays(s, c, &storage);
    // Put the stored values of the summed arrays behind the views (same
    // size, so the viewed memory does not move).
    for (const QuantitySpec& q : Quantities(s)) {
      const std::vector<double> stored = Stored(ls, c, q.array);
      for (const ArrayRef& ref : arrays) {
        if (ref.name != q.array) continue;
        for (std::vector<double>& values : storage.f64) {
          if (values.data() == ref.data && values.size() == stored.size()) {
            std::copy(stored.begin(), stored.end(), values.begin());
          }
        }
      }
    }
    std::vector<Row> rows = built->rows[c];
    if (ls.edit_rows) ls.edit_rows(c, &rows);
    const std::string ledger = ls.other_table ? FixtureLedger(s, c) : FormatRows(rows);
    const Status appended = writer.value().AppendCut(FixtureCutHeader(s, c), arrays, ledger);
    if (!appended.ok()) return appended.error();
  }
  return writer.value().Publish();
}

// ---------------------------------------------------------------------------
// Reference evaluation of the closure (extended precision, plain sums)
// ---------------------------------------------------------------------------
long double LongQuotient(long double numerator, long double denominator) {
  if (numerator == 0.0L) return 0.0L;  // 0/0 counts as 0
  if (denominator == 0.0L) return 1.0L;  // x/0 counts as 1
  return numerator / denominator;
}

struct Reference {
  // Per "ledger/region/quantity": the largest closure with the later cut of
  // its interval, and the largest inventory disagreement.
  std::map<std::string, std::pair<long double, std::uint64_t>> closure;
  std::map<std::string, long double> inventory;
  // The largest closure of all, where it occurs and its signed numerator.
  long double max_closure = -1.0L;
  std::string max_closure_key;
  std::uint64_t max_closure_cut = 0;
  long double max_closure_residual = 0.0L;
  // The largest inventory disagreement of all and where it occurs.
  long double max_inventory = -1.0L;
  std::string max_inventory_key;
  std::uint64_t max_inventory_cut = 0;
  std::string max_inventory_term;
};

// Evaluate the consistent ledger `built` against the STORED arrays.  Blocks
// are visited in the order cut, ledger and region, quantity, and a maximum
// is replaced only by a strictly larger value: the first occurrence wins, as
// the tool documents.
Reference Evaluate(const LedgerSeries& ls, const BuiltLedger& built) {
  const FixtureSpec& s = ls.spec;
  Reference ref;
  for (const BookedBlock& block : built.blocks) {
    const std::uint64_t angular = block.region == "sector" ? ls.sector_cells : s.ntheta;
    const std::string key = block.ledger + "/" + block.region + "/" + block.quantity;
    // One booked inventory (that of the unchanged array) against one stored sum.
    const auto inventory = [&](const char* term, std::uint64_t array_cut, const LongSums& stored) {
      const double booked = static_cast<double>(SumLong(Booked(ls, array_cut, block.array), s.ntheta, angular).sum);
      const long double value = LongQuotient(std::fabs(static_cast<long double>(booked) - stored.sum), stored.abs);
      const auto found = ref.inventory.find(key);
      if (found == ref.inventory.end() || value > found->second) ref.inventory[key] = value;
      if (value > ref.max_inventory) {
        ref.max_inventory = value;
        ref.max_inventory_key = key;
        ref.max_inventory_cut = block.cut;
        ref.max_inventory_term = term;
      }
    };
    const LongSums now = SumLong(Stored(ls, block.cut, block.array), s.ntheta, angular);
    inventory("finish", block.cut, now);
    if (block.cut == 0) continue;
    const LongSums before = SumLong(Stored(ls, block.cut - 1, block.array), s.ntheta, angular);
    inventory("start", block.cut - 1, before);
    long double numerator = now.sum - before.sum;
    long double denominator = now.abs + before.abs;
    for (double transfer : block.transfers) {
      numerator -= static_cast<long double>(transfer);
      denominator += std::fabs(static_cast<long double>(transfer));
    }
    const long double closure = LongQuotient(std::fabs(numerator), denominator);
    const auto found = ref.closure.find(key);
    if (found == ref.closure.end() || closure > found->second.first) ref.closure[key] = {closure, block.cut};
    if (closure > ref.max_closure) {
      ref.max_closure = closure;
      ref.max_closure_key = key;
      ref.max_closure_cut = block.cut;
      ref.max_closure_residual = numerator;
    }
  }
  return ref;
}

// |measured - expected| <= tolerance * |expected|
bool Near(double measured, long double expected, long double tolerance) {
  return std::fabs(static_cast<long double>(measured) - expected) <= tolerance * std::fabs(expected);
}

std::string KeyOf(const JsonValue& entry) {
  return entry["ledger"].text + "/" + entry["region"].text + "/" + entry["quantity"].text;
}

}  // namespace

int main(int argc, char** argv) {
  const char* const program = "amhd-test-archive-replay-ledger";
  std::vector<std::string> args;
  if (!ParseArgs(argc, argv, {"--scratch", "--inspect"}, &args)) return 2;
  const std::string scratch = args[0], inspect = args[1];
  if (!FreshDirectory(scratch)) {
    std::fprintf(stderr, "cannot create the scratch directory %s\n", scratch.c_str());
    return 2;
  }
  Checker check;

  // Runs amhd-inspect --replay-ledger on `dir` with identity `id`.
  const auto replay = [&](const std::string& dir, const std::string& id, const std::string& report,
                          const std::vector<std::string>& extra) {
    std::vector<std::string> argv_ = {inspect, "--series", dir + "/series.txt", "--expected-digest", id,
                                      "--replay-ledger"};
    if (!report.empty()) {
      argv_.push_back("--report");
      argv_.push_back(report);
    }
    argv_.insert(argv_.end(), extra.begin(), extra.end());
    return RunProgram(argv_);
  };

  // The JSON reader itself, on known inputs.
  {
    JsonValue v;
    const bool accepted = JsonReader("{\"a\": [1, -2.5e+3, \"x\\n\\u0009\", null, true, {}], \"b\": {\"c\": 0.125}}\n")
                              .Document(&v);
    check.True("json_reader.accepts_and_keeps_values",
               accepted && v["a"].items.size() == 6 && v["a"].items[1].number == -2500.0 &&
                   v["a"].items[2].text == "x\n\t" && v["a"].items[3].IsNull() && v["a"].items[4].boolean &&
                   v["b"]["c"].number == 0.125 && v["b"]["missing"]["deeper"].IsNull(),
               "numbers, strings, escapes, nesting, chained lookup of a missing member");
    bool rejected = true;
    for (const char* bad : {"{\"a\": 1,}", "{a: 1}", "[1 2]", "{\"a\": nan}", "{\"a\": 01}", "{} {}", "\"open",
                            "{\"a\": inf}", ""}) {
      JsonValue ignored;
      rejected = rejected && !JsonReader(bad).Document(&ignored);
    }
    check.True("json_reader.rejects", rejected, "malformed documents rejected");
  }

  // Rounding-level bounds of a ledger that closes by construction.  With eps
  // = 2^-52 (DBL_EPSILON) and ulp(x) <= eps*|x|:
  //   * a booked inventory is the binary64 nearest to the extended sum and
  //     the tool's compensated sum is within one ulp of the same exact sum,
  //     so |booked - S| <= ulp(S) <= eps*A: disagreement <= eps.  Gate 2 eps.
  //   * `source` is the binary64 nearest to (finish - start - other terms),
  //     so S_k - S_{k-1} - T differs from zero by at most ulp(S_k) +
  //     ulp(S_{k-1}) + ulp(source)/2 <= eps*(A_k + A_{k-1} + |source|) <= eps
  //     times the scale: closure <= eps.  Gate 4 eps.
  const double inventory_bound = 2.0 * DBL_EPSILON;
  const double closure_bound = 4.0 * DBL_EPSILON;

  // ==========================================================================
  // 1. A consistent series: four cuts, one tag, both ledgers, a sector
  // ==========================================================================
  const LedgerSeries good = BaseSeries("ledger-consistent", 4);
  const std::string dir = scratch + "/consistent";
  BuiltLedger good_built;
  const Result<std::string> written = WriteLedgerSeries(dir, good, &good_built);
  if (!check.Accepted("setup.consistent_archive_written", written)) return check.Finish(program);
  const std::string identity = written.value();
  const std::string tree = TreeDigest(dir);
  const std::size_t quantity_count = Quantities(good.spec).size();  // 6 fixed + 1 tag
  std::uint64_t good_rows = 0;
  for (const std::vector<Row>& rows : good_built.rows) good_rows += rows.size();
  {
    // Control of the fixture: the transfers are not all zero.
    bool nonzero = false;
    for (const BookedBlock& block : good_built.blocks) {
      for (double transfer : block.transfers) nonzero = nonzero || (block.cut >= 1 && transfer != 0.0);
    }
    check.True("setup.transfers_are_nonzero", nonzero && good_built.blocks.size() == 4 * 3 * quantity_count,
               "nonzero transfer terms; 4 cuts x 3 blocks x 7 quantities");
  }

  const std::string report = scratch + "/consistent.json";
  {
    const ProgramResult r = replay(dir, identity, report, {});
    check.Equal("consistent.exit_status", std::to_string(r.status), "0");
    check.True("consistent.stdout_names_result",
               Has(r.out, "PASS") && Has(r.out, identity) && Has(r.out, "max closure") && r.err.empty(),
               "summary and PASS line with the identity, nothing on standard error");
    bool ok = false;
    const JsonValue j = ReadReport(report, &ok);
    check.True("consistent.report_is_json", ok, "one well-formed JSON object");
    check.True("consistent.report_head",
               j["tool"].text == "amhd-inspect" && j["mode"].text == "replay-ledger" && j["status"].text == "PASS" &&
                   j.Has("error") && j["error"].IsNull() && j["identity"].text == identity &&
                   j["expected_digest"].text == identity && j["schema"].text == "amhd-series-1" &&
                   j["run_id"].text == "ledger-consistent" && j["ledger_revision"].text == "amhd-ledger-1" &&
                   j["grid"]["nr"].text == "4" && j["grid"]["ntheta"].text == "3",
               "tool, mode replay-ledger, status PASS, error null, identity, schema, run, revision, grid");
    check.Report("consistent.counts",
                 j["cuts"].text == "4" && j["intervals_replayed"].text == "3" &&
                     j["closures_evaluated"].text == std::to_string(3 * 3 * quantity_count) &&
                     j["arrays_summed"].text == std::to_string(4 * quantity_count) &&
                     j["bytes_summed"].text == std::to_string(4 * quantity_count * 12 * 8) &&
                     j["rows"]["total"].text == std::to_string(good_rows) &&
                     j["rows"]["replayed"].text == std::to_string(good_rows - 4 * 3) &&
                     j["rows"]["sector"].text == std::to_string(4 * quantity_count * 8) &&
                     j["rows_not_replayed"]["heating"].text == "4" &&
                     j["rows_not_replayed"]["magnetic_flux_imbalance"].text == "8" &&
                     j["sector"]["run_sector_cells"].text == "2" && j["sector"]["cells"].text == "8",
                 "cuts " + j["cuts"].text + ", intervals " + j["intervals_replayed"].text + ", closures " +
                     j["closures_evaluated"].text + ", arrays " + j["arrays_summed"].text + ", rows " +
                     j["rows"]["total"].text + ", heating " + j["rows_not_replayed"]["heating"].text +
                     ", flux rows " + j["rows_not_replayed"]["magnetic_flux_imbalance"].text,
                 "4 cuts, 3 intervals, 63 closures, 28 arrays, " + std::to_string(good_rows) +
                     " rows, 4 heating rows, 8 flux imbalance rows, sector of 2 angular cells (8 cells)");
    const JsonValue& worst = j["max_closure"];
    check.Report("consistent.max_closure_near_rounding",
                 worst["value"].IsNumber() && worst["value"].number >= 0.0 && worst["value"].number <= closure_bound,
                 worst["value"].text, "a number in [0, " + Num(closure_bound) + "] (4 eps)");
    check.True("consistent.max_closure_location",
               (worst["ledger"].text == "effective" || worst["ledger"].text == "raw") &&
                   (worst["region"].text == "domain" || worst["region"].text == "sector") &&
                   !worst["quantity"].text.empty() && worst["cut"].IsNumber() && worst["cut"].number >= 1.0 &&
                   worst["cut"].number <= 3.0 && worst["signed_residual"].IsNumber() && worst["scale"].number > 0.0,
               "ledger, region, quantity, cut in 1..3, signed residual and positive scale");
    const JsonValue& inventory = j["max_inventory_disagreement"];
    check.Report("consistent.max_inventory_disagreement_near_rounding",
                 inventory["value"].IsNumber() && inventory["value"].number >= 0.0 &&
                     inventory["value"].number <= inventory_bound &&
                     (inventory["term"].text == "start" || inventory["term"].text == "finish") &&
                     inventory["cut"].IsNumber() && !inventory["quantity"].text.empty(),
                 inventory["value"].text, "a number in [0, " + Num(inventory_bound) + "] (2 eps) with its location");
    // The per-(ledger, region, quantity) list: order and content.
    const std::vector<JsonValue>& list = j["closures"].items;
    std::string order;
    bool entries_good = list.size() == 3 * quantity_count;
    for (const JsonValue& e : list) {
      order += KeyOf(e) + " ";
      entries_good = entries_good && e["blocks"].text == "4" && e["intervals"].text == "3" &&
                     e["max_closure"].IsNumber() && e["max_closure"].number <= closure_bound &&
                     e["cut"].number >= 1.0 && e["max_inventory_disagreement"].IsNumber() &&
                     e["max_inventory_disagreement"].number <= inventory_bound;
    }
    check.True("consistent.closure_list_entries", entries_good,
               "21 entries, each with 4 blocks, 3 intervals and rounding-level numbers");
    check.True("consistent.closure_list_order",
               Has(order, "effective/domain/mass effective/domain/pr effective/domain/ptheta effective/domain/lz "
                          "effective/domain/etot effective/domain/flux_phi effective/domain/tag_0 "
                          "effective/sector/mass ") &&
                   Has(order, "effective/sector/tag_0 raw/domain/mass ") && Has(order, "raw/domain/tag_0 ") &&
                   list.size() == 21 && list[6]["array"].text == "tag_mass_0",
               "effective before raw, domain before sector, quantities in series order, tag_0 from tag_mass_0");
    check.True("consistent.gate_reported_as_not_applied",
               j["ledger_closure"]["gate"].text == "not_applied" && j["ledger_closure"]["limit"].IsNull() &&
                   j["ledger_closure"].Has("limit") && !j["not_evaluated"].items.empty() &&
                   Has(j["not_evaluated"].items[0].text, "ledger closure gate (no --max-ledger-closure given"),
               "gate not_applied, limit null, listed under not_evaluated");
    bool names_unread = false;
    for (const JsonValue& item : j["not_evaluated"].items) {
      names_unread = names_unread || Has(item.text, "--verify-all");
    }
    check.True("consistent.report_says_what_is_not_checked", names_unread,
               "not_evaluated names the records this mode does not read");

    // A report is never overwritten.
    const std::string before = ReadFile(report);
    const ProgramResult again = replay(dir, identity, report, {});
    check.True("consistent.existing_report_not_overwritten",
               again.status == 2 && ReadFile(report) == before && Has(again.err, "already exists"),
               "exit 2, report unchanged");
  }
  {
    // The gate, met: a limit far above rounding and far below any defect.
    const std::string gated = scratch + "/consistent-gated.json";
    const ProgramResult r = replay(dir, identity, gated, {"--max-ledger-closure", "1e-12"});
    bool ok = false;
    const JsonValue j = ReadReport(gated, &ok);
    bool gate_listed = false;
    for (const JsonValue& item : j["not_evaluated"].items) gate_listed = gate_listed || Has(item.text, "closure gate");
    check.True("consistent.gate_met",
               r.status == 0 && ok && j["status"].text == "PASS" && j["ledger_closure"]["gate"].text == "applied" &&
                   j["ledger_closure"]["limit"].number == 1e-12 && !gate_listed,
               "exit 0, gate applied with limit 1e-12, not listed under not_evaluated");
    // Without --report nothing is written anywhere.
    const std::string before = TreeDigest(scratch);
    const ProgramResult quiet = replay(dir, identity, "", {});
    check.True("consistent.without_report_writes_nothing", quiet.status == 0 && TreeDigest(scratch) == before,
               "exit 0, scratch tree unchanged");
    // The report may not be written into the archive.
    const ProgramResult inside = replay(dir, identity, dir + "/replay.json", {});
    check.True("consistent.report_inside_archive_refused", inside.status == 2 && inside.out.empty(),
               "exit 2, nothing on standard output");
  }
  {
    // The identity is required to be the expected one, and damage is found
    // by the reader's hash check before a single value is summed.
    const std::string wrong = scratch + "/wrong-digest.json";
    const ProgramResult r = replay(dir, std::string(64, '0'), wrong, {});
    bool ok = false;
    const JsonValue j = ReadReport(wrong, &ok);
    check.True("invalid.wrong_digest",
               r.status == 1 && ok && j["status"].text == "FAIL" && j["error"]["code"].text == "generation_conflict" &&
                   !j.Has("max_closure") && Has(r.err, "FAIL"),
               "exit 1, report FAIL with generation_conflict, no measured values");
    const std::string bad = scratch + "/flipped";
    CopyTree(dir, bad);
    FlipByte(bad + "/epochs/0000000002/etot.bin", 17);
    const std::string out = scratch + "/flipped.json";
    const ProgramResult f = replay(bad, identity, out, {});
    const JsonValue fj = ReadReport(out, &ok);
    check.True("invalid.flipped_byte_in_a_summed_array",
               f.status == 1 && ok && fj["error"]["code"].text == "corrupt" &&
                   Has(fj["error"]["detail"].text, "epochs/0000000002/etot.bin") && !fj.Has("max_closure"),
               "exit 1, corrupt, names the record");
    RemoveTree(bad);
  }

  // ==========================================================================
  // 2. Arrays changed without the ledger: the closure formula
  // ==========================================================================
  {
    // Three stored arrays differ from what the ledger books (grid 4 x 3,
    // sector j < 2, cell k = 3 i + j):
    //   etot of cut 0, cell 0 (in the sector), +0.5 J: opens the interval
    //     ending at cut 1 through the sum of its EARLIER cut only;
    //   mass of cut 2, cell 5 (outside the sector), +0.25 kg: opens the two
    //     intervals around cut 2 and leaves the sector block closed;
    //   lz of cut 3 (the last), cell 6 (in the sector), +0.125 kg.m2/s:
    //     opens the last interval through the sum of its LATER cut only; lz
    //     has both signs, so its sum of absolute values is not its sum.
    LedgerSeries changed = BaseSeries("ledger-arrays-changed", 4);
    changed.edit_stored = [](std::uint64_t cut, const std::string& array, std::vector<double>* values) {
      if (cut == 0 && array == "etot") (*values)[0] += 0.5;
      if (cut == 2 && array == "mass") (*values)[5] += 0.25;
      if (cut == 3 && array == "lz") (*values)[6] += 0.125;
    };
    const std::string bdir = scratch + "/arrays-changed";
    BuiltLedger built;
    const Result<std::string> bid = WriteLedgerSeries(bdir, changed, &built);
    if (check.Accepted("changed.archive_written", bid)) {
      const Reference ref = Evaluate(changed, built);
      // Controls of the reference: it sees rounding on the consistent series
      // and an open ledger here.
      const Reference clean = Evaluate(good, good_built);
      check.Report("changed.reference_control_on_consistent_series",
                   clean.max_closure >= 0.0L && clean.max_closure <= closure_bound &&
                       clean.max_inventory >= 0.0L && clean.max_inventory <= inventory_bound,
                   Num(static_cast<double>(clean.max_closure)), "reference closure of the consistent series <= 4 eps");
      check.Report("changed.reference_control_sees_the_change", ref.max_closure > 1e-3L && ref.max_inventory > 1e-3L,
                   Num(static_cast<double>(ref.max_closure)), "reference closure of the changed series > 1e-3");

      const std::string out = scratch + "/arrays-changed.json";
      const ProgramResult r = replay(bdir, bid.value(), out, {});
      bool ok = false;
      const JsonValue j = ReadReport(out, &ok);
      // Without a gate nothing is gated: the value is reported.
      check.True("changed.ungated_run_reports_only",
                 r.status == 0 && ok && j["status"].text == "PASS" && j["ledger_closure"]["gate"].text == "not_applied",
                 "exit 0, status PASS, gate not applied");
      const JsonValue& worst = j["max_closure"];
      check.Report("changed.max_closure_is_large_and_equals_reference",
                   worst["value"].number > 1e-3 && Near(worst["value"].number, ref.max_closure, 1e-12L),
                   worst["value"].text, Num(static_cast<double>(ref.max_closure)) + " within 1e-12 relative");
      check.Report("changed.max_closure_location",
                   KeyOf(worst) == ref.max_closure_key && worst["cut"].text == std::to_string(ref.max_closure_cut),
                   KeyOf(worst) + " cut " + worst["cut"].text,
                   ref.max_closure_key + " cut " + std::to_string(ref.max_closure_cut));
      // The signed residual is the amount by which the array was changed
      // (with the sign of the side it entered on).
      const double residual = std::fabs(worst["signed_residual"].number);
      const bool is_a_change =
          Near(residual, 0.5L, 1e-12L) || Near(residual, 0.25L, 1e-12L) || Near(residual, 0.125L, 1e-12L);
      check.Report("changed.signed_residual_is_the_change",
                   Near(worst["signed_residual"].number, ref.max_closure_residual, 1e-12L) && is_a_change,
                   worst["signed_residual"].text,
                   Num(static_cast<double>(ref.max_closure_residual)) + " within 1e-12 relative (one of the changes)");
      // Every entry against the reference.  Open: the three blocks of etot,
      // the two domain blocks of mass, the three blocks of lz.  The other 13
      // entries (the sector of mass included) stay at rounding level.
      bool all_match = j["closures"].items.size() == ref.closure.size() && ref.closure.size() == 21;
      int open = 0;
      std::string detail;
      for (const JsonValue& e : j["closures"].items) {
        const auto closure = ref.closure.find(KeyOf(e));
        const auto inventory = ref.inventory.find(KeyOf(e));
        if (closure == ref.closure.end() || inventory == ref.inventory.end()) {
          all_match = false;
          continue;
        }
        const bool is_open = closure->second.first > 1e-6L;
        bool match = is_open ? Near(e["max_closure"].number, closure->second.first, 1e-12L) &&
                                   e["cut"].text == std::to_string(closure->second.second)
                             : e["max_closure"].IsNumber() && e["max_closure"].number <= closure_bound;
        match = match && (inventory->second > 1e-6L
                              ? Near(e["max_inventory_disagreement"].number, inventory->second, 1e-12L)
                              : e["max_inventory_disagreement"].IsNumber() &&
                                    e["max_inventory_disagreement"].number <= inventory_bound);
        if (is_open) {
          ++open;
          detail += KeyOf(e) + "=" + e["max_closure"].text + "@" + e["cut"].text + " ";
        }
        all_match = all_match && match;
      }
      check.Report("changed.every_entry_equals_reference", all_match && open == 8, detail,
                   "8 open entries (etot x3, mass domain x2, lz x3) equal to the reference within 1e-12 relative, "
                   "closure, cut and inventory disagreement; the 13 other entries at rounding level");
      const JsonValue& inventory = j["max_inventory_disagreement"];
      check.Report("changed.inventory_disagreement_equals_reference",
                   Near(inventory["value"].number, ref.max_inventory, 1e-12L) &&
                       KeyOf(inventory) == ref.max_inventory_key &&
                       inventory["cut"].text == std::to_string(ref.max_inventory_cut) &&
                       inventory["term"].text == ref.max_inventory_term,
                   inventory["value"].text + " " + KeyOf(inventory) + " " + inventory["term"].text + " cut " +
                       inventory["cut"].text,
                   Num(static_cast<double>(ref.max_inventory)) + " " + ref.max_inventory_key + " " +
                       ref.max_inventory_term + " cut " + std::to_string(ref.max_inventory_cut));

      // The gate, not met: exit 1, and the report still holds the values.
      const std::string gated = scratch + "/arrays-changed-gated.json";
      const ProgramResult g = replay(bdir, bid.value(), gated, {"--max-ledger-closure", "1e-10"});
      const JsonValue gj = ReadReport(gated, &ok);
      check.True("changed.gate_not_met_exit_status", g.status == 1 && Has(g.err, "FAIL") && !Has(g.out, "PASS"),
                 "exit 1, FAIL on standard error, no PASS line");
      check.True("changed.gate_not_met_report",
                 ok && gj["status"].text == "FAIL" && gj["error"]["code"].text == "nonphysical" &&
                     Has(gj["error"]["detail"].text, "exceeds the limit 1e-10") &&
                     Has(gj["error"]["detail"].text, "cut: " + worst["cut"].text) &&
                     Has(gj["error"]["detail"].text, "quantity " + worst["quantity"].text) &&
                     gj["ledger_closure"]["gate"].text == "applied" && gj["ledger_closure"]["limit"].number == 1e-10 &&
                     gj["max_closure"]["value"].text == worst["value"].text &&
                     gj["closures"].items.size() == j["closures"].items.size(),
                 "report written: status FAIL, nonphysical, names limit, cut and quantity, same measured values");
      // A limit above the measured closure is met.
      const ProgramResult loose = replay(bdir, bid.value(), "", {"--max-ledger-closure", "0.5"});
      check.Equal("changed.gate_above_the_closure_is_met", std::to_string(loose.status), "0");
    }
    RemoveTree(bdir);
  }
  {
    // The sums are compensated.  pr of cut 1 is stored as 1e16, 1, -1e16, 1
    // and zeros: its exact sum is 2, a plain binary64 summation in storage
    // order gives 1 (1e16 + 1 rounds back to 1e16).  A finish of 1e16 is
    // booked for it, so that this block is the largest inventory
    // disagreement and the report shows the sum the tool formed.  The series
    // has no sector rows: the sector of this array would disagree as well.
    LedgerSeries ill = BaseSeries("ledger-ill-conditioned-sum", 3);
    ill.sector_rows = false;
    ill.edit_stored = [](std::uint64_t cut, const std::string& array, std::vector<double>* values) {
      if (cut != 1 || array != "pr") return;
      values->assign(values->size(), 0.0);
      (*values)[0] = 1.0e16;
      (*values)[1] = 1.0;
      (*values)[2] = -1.0e16;
      (*values)[3] = 1.0;
    };
    ill.edit_rows = [](std::uint64_t cut, std::vector<Row>* rows) {
      if (cut == 1) (*rows)[FindRow(*rows, "effective", "domain", "pr", "finish")][kValue] = Num(1.0e16);
    };
    const std::string idir = scratch + "/ill-conditioned-sum";
    BuiltLedger built;
    const Result<std::string> iid = WriteLedgerSeries(idir, ill, &built);
    if (check.Accepted("compensated.archive_written", iid)) {
      const std::string out = scratch + "/ill-conditioned-sum.json";
      const ProgramResult r = replay(idir, iid.value(), out, {});
      bool ok = false;
      const JsonValue j = ReadReport(out, &ok);
      const JsonValue& inventory = j["max_inventory_disagreement"];
      check.Report("compensated.sum_of_an_ill_conditioned_array_is_exact",
                   r.status == 0 && ok && inventory["quantity"].text == "pr" &&
                       inventory["ledger"].text == "effective" && inventory["region"].text == "domain" &&
                       inventory["cut"].text == "1" &&
                       inventory["term"].text == "finish" && inventory["booked"].text == "10000000000000000" &&
                       inventory["summed"].text == "2",
                   "summed " + inventory["summed"].text + " (" + inventory["quantity"].text + ", " +
                       inventory["term"].text + ", cut " + inventory["cut"].text + ")",
                   "summed 2 (pr, finish, cut 1); a plain summation would give 1");
    }
    RemoveTree(idir);
  }

  // ==========================================================================
  // 3. Malformed and incomplete tables: exit 1, class, message with the cut
  // ==========================================================================
  struct Defect {
    std::string name;
    std::function<void(LedgerSeries*)> apply;
    Code code;
    std::vector<std::string> needles;  // every one must be in error.detail
  };
  // Applies `edit` to the rows of cut `cut` only.
  const auto at_cut = [](std::uint64_t cut, std::function<void(std::vector<Row>*)> edit) {
    return [cut, edit](LedgerSeries* ls) {
      ls->edit_rows = [cut, edit](std::uint64_t c, std::vector<Row>* rows) {
        if (c == cut) edit(rows);
      };
    };
  };
  const std::vector<Defect> defects = {
      {"missing_term",
       at_cut(1, [](std::vector<Row>* rows) { EraseRow(rows, "effective", "domain", "lz", "source"); }),
       Code::corrupt,
       {"ledger.tsv of cut 1", "quantity lz", "term 'source' is missing", "cut: 1"}},
      {"missing_block",
       at_cut(2, [](std::vector<Row>* rows) {
         for (std::size_t n = rows->size(); n-- > 0;) {
           const Row& row = (*rows)[n];
           if (row[kLedger] == "effective" && row[kRegion] == "domain" && row[kQuantity] == "tag_0") {
             rows->erase(rows->begin() + static_cast<std::ptrdiff_t>(n));
           }
         }
       }),
       Code::corrupt,
       {"ledger.tsv of cut 2", "quantity tag_0", "no row at all", "cut: 2"}},
      {"incomplete_sector_block",
       at_cut(1, [](std::vector<Row>* rows) { EraseRow(rows, "effective", "sector", "etot", "boundary"); }),
       Code::corrupt,
       {"ledger.tsv of cut 1", "region sector", "quantity etot", "term 'boundary' is missing"}},
      {"incomplete_raw_block",
       at_cut(0, [](std::vector<Row>* rows) { EraseRow(rows, "raw", "domain", "pr", "cumulative_scale"); }),
       Code::corrupt,
       {"ledger.tsv of cut 0", "ledger raw", "quantity pr", "term 'cumulative_scale' is missing", "cut: 0"}},
      {"duplicated_row",
       at_cut(2, [](std::vector<Row>* rows) {
         rows->push_back((*rows)[FindRow(*rows, "raw", "domain", "etot", "finish")]);
       }),
       Code::corrupt,
       {"ledger.tsv of cut 2", "duplicate row", "raw, domain, etot, finish", "cut: 2"}},
      {"duplicated_counted_row",
       at_cut(1, [](std::vector<Row>* rows) {
         rows->push_back((*rows)[FindRow(*rows, "effective", "domain", "heating", "booked")]);
       }),
       Code::corrupt,
       {"ledger.tsv of cut 1", "duplicate row", "heating, booked"}},
      {"wrong_revision_token",
       at_cut(1, [](std::vector<Row>* rows) { (*rows)[3][kRevision] = "amhd-ledger-2"; }),
       Code::unsupported,
       {"ledger.tsv of cut 1", "table revision 'amhd-ledger-2' is not implemented", "line 5", "cut: 1"}},
      {"another_table",
       [](LedgerSeries* ls) { ls->other_table = true; },
       Code::unsupported,
       {"ledger.tsv of cut 0", "not the header of table revision amhd-ledger-1", "cut: 0"}},
      {"t_start_not_previous_cut",
       at_cut(2, [](std::vector<Row>* rows) {
         for (Row& row : *rows) row[kTStart] = "0";  // the time of cut 0; the previous cut is at 10 s
       }),
       Code::generation_conflict,
       {"ledger.tsv of cut 2", "t_start_s 0 is not the elapsed time 10 s of the previous cut 1", "cut: 2"}},
      {"t_start_of_cut_0_not_its_own_time",
       at_cut(0, [](std::vector<Row>* rows) { (*rows)[0][kTStart] = "-1"; }),
       Code::generation_conflict,
       {"ledger.tsv of cut 0", "t_start_s -1 is not the elapsed time 0 s of the cut", "cut: 0"}},
      {"t_finish_not_the_cut",
       at_cut(1, [](std::vector<Row>* rows) { (*rows)[7][kTFinish] = "10.5"; }),
       Code::generation_conflict,
       {"ledger.tsv of cut 1", "t_finish_s 10.5 is not the elapsed time 10 s of the cut", "line 9"}},
      {"value_not_canonical",
       at_cut(1, [](std::vector<Row>* rows) { (*rows)[2][kValue] = "1.0"; }),
       Code::corrupt,
       {"ledger.tsv of cut 1", "value is not the canonical text of a finite binary64", "line 4"}},
      {"value_not_finite",
       at_cut(2, [](std::vector<Row>* rows) { (*rows)[2][kValue] = "nan"; }),
       Code::corrupt,
       {"ledger.tsv of cut 2", "value is not the canonical text of a finite binary64"}},
      {"unknown_quantity",
       at_cut(1, [](std::vector<Row>* rows) {
         Row extra = (*rows)[0];
         extra[kQuantity] = "charge";
         rows->push_back(extra);
       }),
       Code::corrupt,
       {"ledger.tsv of cut 1", "unknown quantity 'charge'"}},
      {"tag_the_series_does_not_have",
       at_cut(1, [](std::vector<Row>* rows) {
         Row extra = (*rows)[0];
         extra[kQuantity] = "tag_1";
         rows->push_back(extra);
       }),
       Code::corrupt,
       {"ledger.tsv of cut 1", "unknown quantity 'tag_1'", "the series has 1 tag(s)"}},
      {"unknown_term",
       at_cut(1, [](std::vector<Row>* rows) {
         // `boundary` is a term of a sector, not of the domain.
         (*rows)[FindRow(*rows, "effective", "domain", "mass", "inflow_inner")][kTerm] = "boundary";
       }),
       Code::corrupt,
       {"ledger.tsv of cut 1", "unknown term 'boundary' of region domain"}},
      {"unknown_term_of_a_counted_quantity",
       at_cut(2, [](std::vector<Row>* rows) {
         // `max_relative` is a term of magnetic_flux_imbalance, not of heating.
         (*rows)[FindRow(*rows, "effective", "domain", "heating", "booked")][kTerm] = "max_relative";
       }),
       Code::corrupt,
       {"ledger.tsv of cut 2", "unknown term 'max_relative' of quantity 'heating'", "cut: 2"}},
      {"unknown_region",
       at_cut(1, [](std::vector<Row>* rows) { (*rows)[1][kRegion] = "shell"; }),
       Code::corrupt,
       {"ledger.tsv of cut 1", "unknown region 'shell'", "line 3"}},
      {"unknown_ledger",
       at_cut(1, [](std::vector<Row>* rows) { (*rows)[0][kLedger] = "net"; }),
       Code::corrupt,
       {"ledger.tsv of cut 1", "unknown ledger 'net'"}},
      {"raw_ledger_of_a_sector",
       at_cut(1, [](std::vector<Row>* rows) {
         Row extra = (*rows)[FindRow(*rows, "effective", "sector", "mass", "start")];
         extra[kLedger] = "raw";
         rows->push_back(extra);
       }),
       Code::corrupt,
       {"ledger.tsv of cut 1", "ledger raw with region sector"}},
      {"cut_0_with_a_transfer",
       at_cut(0, [](std::vector<Row>* rows) {
         (*rows)[FindRow(*rows, "effective", "domain", "mass", "inflow_outer")][kValue] = "0.5";
       }),
       Code::corrupt,
       {"ledger.tsv of cut 0", "quantity mass", "term 'inflow_outer' is 0.5, not 0", "cut: 0"}},
      {"cut_0_start_differs_from_finish",
       at_cut(0, [](std::vector<Row>* rows) {
         (*rows)[FindRow(*rows, "effective", "sector", "lz", "start")][kValue] = "3";
       }),
       Code::corrupt,
       {"ledger.tsv of cut 0", "quantity lz", "start 3 differs from finish"}},
      {"transfers_that_overflow",
       at_cut(1, [](std::vector<Row>* rows) {
         // Two terms of 1.7e308 each: their sum is beyond binary64.
         (*rows)[FindRow(*rows, "raw", "domain", "etot", "inflow_inner")][kValue] = Num(1.7e308);
         (*rows)[FindRow(*rows, "raw", "domain", "etot", "inflow_outer")][kValue] = Num(1.7e308);
       }),
       Code::nonphysical,
       {"ledger.tsv of cut 1", "the sums of the closure of quantity etot overflow binary64", "ledger raw", "cut: 1"}},
      {"array_sum_that_overflows",
       [](LedgerSeries* ls) {
         ls->edit_stored = [](std::uint64_t cut, const std::string& array, std::vector<double>* values) {
           if (cut == 2 && array == "pr") (*values)[0] = (*values)[1] = 1.7e308;
         };
       },
       Code::nonphysical,
       {"the sum of array pr of cut 2 overflows binary64", "epochs/0000000002/pr.bin", "cut: 2"}},
      {"sector_rows_without_run_sector_cells",
       [](LedgerSeries* ls) { ls->sector_key = false; },
       Code::corrupt,
       {"ledger.tsv of cut 0", "sector row(s)", "config.txt has no key run_sector_cells", "cut: 0"}},
      {"run_sector_cells_above_ntheta",
       [](LedgerSeries* ls) { ls->sector_key_text = "4"; },
       Code::corrupt,
       {"sector row(s)", "run_sector_cells = 4 of config.txt is outside 1 .. Ntheta = 3"}},
      {"run_sector_cells_zero",
       [](LedgerSeries* ls) { ls->sector_key_text = "0"; },
       Code::corrupt,
       {"sector row(s)", "run_sector_cells = 0 of config.txt is outside 1 .. Ntheta = 3"}},
      {"run_sector_cells_not_a_count",
       [](LedgerSeries* ls) { ls->sector_key_text = "two"; },
       Code::corrupt,
       {"sector row(s)", "run_sector_cells of config.txt is not a decimal count"}},
  };
  for (const Defect& defect : defects) {
    LedgerSeries ls = BaseSeries("ledger-" + defect.name, 3);
    defect.apply(&ls);
    const std::string ddir = scratch + "/" + defect.name;
    BuiltLedger built;
    const Result<std::string> did = WriteLedgerSeries(ddir, ls, &built);
    if (!did.ok()) {
      check.Report("defect." + defect.name, false, "fixture not written: " + did.error().Describe(),
                   "an archive holding the defect");
      continue;
    }
    const std::string out = scratch + "/" + defect.name + ".json";
    const ProgramResult r = replay(ddir, did.value(), out, {"--max-ledger-closure", "1"});
    bool ok = false;
    const JsonValue j = ReadReport(out, &ok);
    const std::string detail = j["error"]["detail"].text;
    bool good_report = ok && j["status"].text == "FAIL" && j["mode"].text == "replay-ledger" &&
                       j["error"]["code"].text == CodeName(defect.code) && !j.Has("max_closure");
    std::string expected = std::string("exit 1, report FAIL with ") + CodeName(defect.code);
    for (const std::string& needle : defect.needles) {
      good_report = good_report && Has(detail, needle);
      expected += " naming '" + needle + "'";
    }
    check.Report("defect." + defect.name,
                 r.status == 1 && good_report && Has(r.err, "FAIL") && Has(r.err, CodeName(defect.code)) &&
                     !Has(r.out, "PASS"),
                 "exit " + std::to_string(r.status) + ", " + j["error"]["code"].text + ": " + detail, expected);
    RemoveTree(ddir);
  }

  // ==========================================================================
  // 4. What is optional: sector, raw ledger, tags, intervals
  // ==========================================================================
  {
    // No sector rows: run_sector_cells is not needed, whatever config.txt says.
    LedgerSeries plain = BaseSeries("ledger-effective-only", 3);
    plain.spec.tags.clear();
    plain.sector_rows = false;
    plain.raw_ledger = false;
    plain.sector_key = false;
    const std::string pdir = scratch + "/effective-only";
    BuiltLedger built;
    const Result<std::string> pid = WriteLedgerSeries(pdir, plain, &built);
    if (check.Accepted("optional.effective_only_archive_written", pid)) {
      const std::string out = scratch + "/effective-only.json";
      const ProgramResult r = replay(pdir, pid.value(), out, {"--max-ledger-closure", "1e-12"});
      bool ok = false;
      const JsonValue j = ReadReport(out, &ok);
      check.True("optional.effective_domain_ledger_alone_is_enough",
                 r.status == 0 && ok && j["status"].text == "PASS" && j["closures"].items.size() == 6 &&
                     j["closures_evaluated"].text == "12" && j["sector"].Has("run_sector_cells") &&
                     j["sector"]["run_sector_cells"].IsNull() && j["rows"]["sector"].text == "0" &&
                     j["max_closure"]["value"].number <= closure_bound,
                 "exit 0 without sector, raw ledger, tags and run_sector_cells: 6 entries, 12 closures");
    }
    RemoveTree(pdir);
  }
  {
    // An array that is identically zero and booked as such (a run without
    // toroidal flux): every quotient of it is 0/0 and counts as 0.
    LedgerSeries zero = BaseSeries("ledger-zero-array", 3);
    zero.zero_array = "flux_phi";
    const std::string zdir = scratch + "/zero-array";
    BuiltLedger built;
    const Result<std::string> zid = WriteLedgerSeries(zdir, zero, &built);
    if (check.Accepted("optional.zero_array_archive_written", zid)) {
      const std::string out = scratch + "/zero-array.json";
      const ProgramResult r = replay(zdir, zid.value(), out, {"--max-ledger-closure", "1e-12"});
      bool ok = false;
      const JsonValue j = ReadReport(out, &ok);
      bool zeros = ok && j["closures"].items.size() == 21;
      int seen = 0;
      for (const JsonValue& e : j["closures"].items) {
        if (e["quantity"].text != "flux_phi") continue;
        ++seen;
        zeros = zeros && e["max_closure"].text == "0" && e["max_inventory_disagreement"].text == "0";
      }
      check.True("optional.zero_over_zero_counts_as_zero", r.status == 0 && zeros && seen == 3,
                 "exit 0 under the gate; closure and inventory disagreement of flux_phi exactly 0 in all 3 blocks");
    }
    RemoveTree(zdir);
    // The same series with a finish of 1 Wb booked for the zero array at
    // cut 1: x/0 counts as 1.  The inventories are reported, not gated.
    LedgerSeries nonzero = BaseSeries("ledger-zero-array-booked-nonzero", 3);
    nonzero.zero_array = "flux_phi";
    nonzero.edit_rows = [](std::uint64_t cut, std::vector<Row>* rows) {
      if (cut == 1) (*rows)[FindRow(*rows, "effective", "domain", "flux_phi", "finish")][kValue] = "1";
    };
    const std::string ndir = scratch + "/zero-array-booked-nonzero";
    const Result<std::string> nid = WriteLedgerSeries(ndir, nonzero, &built);
    if (check.Accepted("optional.zero_array_booked_nonzero_archive_written", nid)) {
      const std::string out = scratch + "/zero-array-booked-nonzero.json";
      const ProgramResult r = replay(ndir, nid.value(), out, {"--max-ledger-closure", "1e-12"});
      bool ok = false;
      const JsonValue j = ReadReport(out, &ok);
      const JsonValue& inventory = j["max_inventory_disagreement"];
      check.Report("optional.nonzero_over_zero_counts_as_one",
                   r.status == 0 && ok && inventory["value"].text == "1" && inventory["quantity"].text == "flux_phi" &&
                       inventory["ledger"].text == "effective" && inventory["region"].text == "domain" &&
                       inventory["cut"].text == "1" && inventory["term"].text == "finish" &&
                       inventory["booked"].text == "1" && inventory["summed"].text == "0" &&
                       inventory["scale"].text == "0" && j["max_closure"]["value"].number <= closure_bound,
                   "exit " + std::to_string(r.status) + ", disagreement " + inventory["value"].text + " (" +
                       inventory["quantity"].text + ", " + inventory["term"].text + ", cut " +
                       inventory["cut"].text + ")",
                   "exit 0 (inventories are not gated), disagreement exactly 1 (flux_phi, finish, cut 1)");
    }
    RemoveTree(ndir);
  }
  {
    // One cut: no interval.  The replay still checks the table and the
    // inventories; a gate that was asked for cannot be evaluated and fails.
    const LedgerSeries single = BaseSeries("ledger-one-cut", 1);
    const std::string sdir = scratch + "/one-cut";
    BuiltLedger built;
    const Result<std::string> sid = WriteLedgerSeries(sdir, single, &built);
    if (check.Accepted("optional.one_cut_archive_written", sid)) {
      const std::string out = scratch + "/one-cut.json";
      const ProgramResult r = replay(sdir, sid.value(), out, {});
      bool ok = false;
      const JsonValue j = ReadReport(out, &ok);
      check.True("optional.one_cut_without_gate",
                 r.status == 0 && ok && j["status"].text == "PASS" && j["cuts"].text == "1" &&
                     j["intervals_replayed"].text == "0" && j["closures_evaluated"].text == "0" &&
                     j["max_closure"].Has("value") && j["max_closure"]["value"].IsNull() &&
                     j["max_inventory_disagreement"]["value"].IsNumber() &&
                     j["max_inventory_disagreement"]["value"].number <= inventory_bound &&
                     j["closures"].items.size() == 21 && j["closures"].items[0]["max_closure"].IsNull(),
                 "exit 0, no interval, max_closure null, inventories still compared");
      const std::string gated = scratch + "/one-cut-gated.json";
      const ProgramResult g = replay(sdir, sid.value(), gated, {"--max-ledger-closure", "1e-12"});
      const JsonValue gj = ReadReport(gated, &ok);
      check.True("optional.one_cut_with_gate_fails",
                 g.status == 1 && ok && gj["status"].text == "FAIL" &&
                     gj["error"]["code"].text == "missing_coverage" && Has(gj["error"]["detail"].text, "no interval"),
                 "exit 1, missing_coverage: a gate without any interval is not met");
    }
    RemoveTree(sdir);
  }

  // ==========================================================================
  // 5. Usage errors: exit 2
  // ==========================================================================
  const std::string series = dir + "/series.txt";
  const struct {
    const char* name;
    std::vector<std::string> argv;
  } usage[] = {
      {"replay_without_expected_digest", {inspect, "--series", series, "--replay-ledger"}},
      {"replay_and_verify_all",
       {inspect, "--series", series, "--expected-digest", identity, "--replay-ledger", "--verify-all"}},
      {"replay_and_print_identity", {inspect, "--series", series, "--replay-ledger", "--print-identity"}},
      {"all_three_modes",
       {inspect, "--series", series, "--expected-digest", identity, "--replay-ledger", "--verify-all",
        "--print-identity"}},
      {"closure_limit_with_verify_all",
       {inspect, "--series", series, "--expected-digest", identity, "--verify-all", "--max-ledger-closure", "1e-10"}},
      {"closure_limit_with_print_identity",
       {inspect, "--series", series, "--print-identity", "--max-ledger-closure", "1e-10"}},
      {"flux_limit_with_replay",
       {inspect, "--series", series, "--expected-digest", identity, "--replay-ledger", "--max-flux-imbalance",
        "1e-10"}},
      {"negative_closure_limit",
       {inspect, "--series", series, "--expected-digest", identity, "--replay-ledger", "--max-ledger-closure", "-1"}},
      {"nan_closure_limit",
       {inspect, "--series", series, "--expected-digest", identity, "--replay-ledger", "--max-ledger-closure", "nan"}},
      {"closure_limit_with_trailing_text",
       {inspect, "--series", series, "--expected-digest", identity, "--replay-ledger", "--max-ledger-closure", "1x"}},
      {"closure_limit_without_value",
       {inspect, "--series", series, "--expected-digest", identity, "--replay-ledger", "--max-ledger-closure"}},
      {"closure_limit_repeated",
       {inspect, "--series", series, "--expected-digest", identity, "--replay-ledger", "--max-ledger-closure", "1",
        "--max-ledger-closure", "2"}},
      {"report_directory_missing",
       {inspect, "--series", series, "--expected-digest", identity, "--replay-ledger", "--report",
        scratch + "/no-such-dir/report.json"}},
  };
  for (const auto& u : usage) {
    const ProgramResult r = RunProgram(u.argv);
    check.Report(std::string("usage.") + u.name, r.status == 2 && r.out.empty() && !r.err.empty(),
                 "exit " + std::to_string(r.status) + ", stdout " + (r.out.empty() ? "empty" : "NOT empty"),
                 "exit 2, stdout empty, message on stderr");
  }
  {
    const ProgramResult r = RunProgram({inspect});
    check.True("usage.text_names_the_mode",
               r.status == 2 && Has(r.err, "--replay-ledger") && Has(r.err, "--max-ledger-closure"),
               "the usage text shows --replay-ledger and --max-ledger-closure");
  }

  // The archive was never modified by any of the runs above.
  check.Equal("archive.untouched_by_all_runs", TreeDigest(dir), tree);
  check.Accepted("archive.still_opens", Series::Open(dir, identity, kSeriesSchema));

  RemoveTree(scratch);
  return check.Finish(program);
}
