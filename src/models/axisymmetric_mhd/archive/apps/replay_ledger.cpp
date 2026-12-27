// apps/replay_ledger.cpp -- independent replay of the conservation ledger of
// a sealed `amhd-series-1` archive.  The contract (table revision
// `amhd-ledger-1`, the quotients, the error classes, the memory bound) is in
// replay_ledger.hpp.  This file depends on the reader and the codec only.
#include "replay_ledger.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <set>

namespace amhd_inspect {

namespace {

using namespace AMPS::MHD;
using namespace AMPS::MHD::Archive;

const char* const kOperation = "amhd-inspect::ReplayLedger";

// ---------------------------------------------------------------------------
// The closed token sets of revision amhd-ledger-1
// ---------------------------------------------------------------------------
// Columns of a row, in header order.
enum Column : std::size_t {
  kColRevision = 0,
  kColLedger = 1,
  kColRegion = 2,
  kColQuantity = 3,
  kColUnit = 4,
  kColStart = 5,
  kColFinish = 6,
  kColTerm = 7,
  kColValue = 8,
  kColumnCount = 9
};

// The (ledger, region) pairs that can hold a replayed block, in report order
// (ledger effective before raw, region domain before sector).  The pair
// (raw, sector) does not exist in the revision.
struct BlockKind {
  const char* ledger;
  const char* region;
  bool sector;  // sums over the sector cells instead of all cells
};
const BlockKind kBlockKinds[] = {
    {"effective", "domain", false},
    {"effective", "sector", true},
    {"raw", "domain", false},
};
constexpr std::size_t kBlockKindCount = sizeof kBlockKinds / sizeof kBlockKinds[0];
// Every replayed quantity needs this block, complete, in every cut.
constexpr std::size_t kEffectiveDomain = 0;

// Terms of a replayed block.  `transfer` marks the terms that are added to T
// (what crossed the boundary of the region or was created inside it).
struct TermRule {
  const char* name;
  bool domain;    // a term of region domain
  bool sector;    // a term of region sector
  bool transfer;  // part of T
};
const TermRule kTerms[] = {
    {"start", true, true, false},
    {"finish", true, true, false},
    {"inflow_inner", true, false, true},
    {"inflow_outer", true, false, true},
    {"inflow_lower", true, false, true},
    {"inflow_upper", true, false, true},
    {"boundary", false, true, true},
    {"source", true, true, true},
    {"equilibrium", true, true, true},
    {"residual", true, true, false},
    {"cumulative_residual", true, true, false},
    {"cumulative_scale", true, true, false},
};
constexpr std::size_t kTermCount = sizeof kTerms / sizeof kTerms[0];
constexpr std::size_t kTermStart = 0;
constexpr std::size_t kTermFinish = 1;

bool TermBelongs(const BlockKind& kind, std::size_t term) {
  return kind.sector ? kTerms[term].sector : kTerms[term].domain;
}

// One replayed quantity and the stored array it is summed from.
struct Quantity {
  std::string name;   // token of column `quantity`
  std::string array;  // array name of the cut, without suffix
};

// The quantities every series has; token and array name are the same.
const char* const kFixedQuantities[] = {"mass", "pr", "ptheta", "lz", "etot", "flux_phi"};
constexpr std::size_t kFixedQuantityCount = sizeof kFixedQuantities / sizeof kFixedQuantities[0];

// The replayed quantities of a series, in report order: the fixed ones, then
// one per tag (tag q <-> array tag_mass_<q>).
std::vector<Quantity> ReplayedQuantities(const SeriesInfo& info) {
  std::vector<Quantity> quantities;
  for (const char* name : kFixedQuantities) quantities.push_back(Quantity{name, name});
  for (std::size_t q = 0; q < info.tag_names.size(); ++q) {
    quantities.push_back(Quantity{"tag_" + FormatU64(q), "tag_mass_" + FormatU64(q)});
  }
  return quantities;
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------
// What the tool was asked to do, repeated in every error.
struct Context {
  std::string requested;
};

// An error found in ledger.tsv of cut `cut`.  `record` is the line or the
// block; `problem` says what is wrong and repeats the cut ordinal.
Error LedgerError(Code code, const Context& context, std::uint64_t cut, const std::string& record,
                  const std::string& problem) {
  Where where;
  where.file = CutRecordPath(cut, "ledger.tsv");
  where.record = record;
  where.cut = static_cast<std::int64_t>(cut);
  return MakeArchiveError(code, kOperation, context.requested,
                          "ledger.tsv of cut " + FormatU64(cut) + ": " + problem, where);
}

std::string Quoted(const std::string& text) { return "'" + text + "'"; }

// Canonical text of a finite number, for messages.
std::string Num(double value) {
  Result<std::string> text = FormatF64(value);
  return text.ok() ? text.value() : std::string("non-finite");
}

// ---------------------------------------------------------------------------
// Parsed table of one cut
// ---------------------------------------------------------------------------
// One (ledger, region, quantity) of one cut.
struct Block {
  bool any = false;                 // at least one row
  bool present[kTermCount] = {};    // rows seen, by term
  double value[kTermCount] = {};    // their values, unit of the quantity
};

struct CutLedger {
  // Blocks of the replayed quantities; index = kind * quantities + quantity.
  std::vector<Block> blocks;
  std::uint64_t rows_sector = 0;    // rows with region `sector`
};

std::vector<std::string> SplitFields(const std::string& line) {
  std::vector<std::string> fields;
  std::size_t begin = 0;
  for (;;) {
    const std::size_t tab = line.find('\t', begin);
    if (tab == std::string::npos) {
      fields.push_back(line.substr(begin));
      return fields;
    }
    fields.push_back(line.substr(begin, tab - begin));
    begin = tab + 1;
  }
}

// Read one of the three numbers of a row (strict canonical binary64).
Result<double> NumberOf(const std::vector<std::string>& fields, Column column, const char* name,
                        const Context& context, std::uint64_t cut, const std::string& record) {
  Result<double> value = ParseF64(fields[column]);
  if (!value.ok()) {
    return LedgerError(Code::corrupt, context, cut, record,
                       std::string(name) + " is not the canonical text of a finite binary64: " +
                           value.error().detail);
  }
  return value;
}

// Parse and check ledger.tsv of cut `cut` against revision amhd-ledger-1.
// `t_start_s` and `t_finish_s` are the elapsed times [s] every row must
// carry.  Fills `out` and adds the row counts to `report`.
Status ParseCutLedger(const std::string& text, std::uint64_t cut, double t_start_s, double t_finish_s,
                      const std::vector<Quantity>& quantities, const Context& context, CutLedger* out,
                      ReplayReport* report) {
  const std::size_t quantity_count = quantities.size();
  out->blocks.assign(kBlockKindCount * quantity_count, Block());
  out->rows_sector = 0;
  // Keys (ledger, region, quantity, term) of the counted rows, which have no
  // block: a duplicate among them is refused like any other.
  std::set<std::string> counted_keys;

  std::size_t line_number = 0;
  std::size_t begin = 0;
  while (begin < text.size()) {
    ++line_number;
    std::size_t end = text.find('\n', begin);
    if (end == std::string::npos) end = text.size();
    const std::string line = text.substr(begin, end - begin);
    begin = end + 1;
    const std::string record = "line " + FormatU64(line_number);

    if (line_number == 1) {
      if (line != kLedgerHeader) {
        std::string found;
        for (const std::string& field : SplitFields(line)) {
          if (found.size() > 200) {
            found += ", ...";
            break;
          }
          found += (found.empty() ? "" : ", ") + field;
        }
        return LedgerError(Code::unsupported, context, cut, record,
                           "the header is not the header of table revision " +
                               std::string(kLedgerRevision) + " (found the columns: " + found + ")");
      }
      continue;
    }

    const std::vector<std::string> fields = SplitFields(line);
    if (fields.size() != kColumnCount) {
      return LedgerError(Code::corrupt, context, cut, record,
                         FormatU64(fields.size()) + " fields instead of " + FormatU64(kColumnCount));
    }
    if (fields[kColRevision] != kLedgerRevision) {
      return LedgerError(Code::unsupported, context, cut, record,
                         "table revision " + Quoted(fields[kColRevision]) + " is not implemented; only " +
                             Quoted(kLedgerRevision) + " is");
    }

    // --- ledger and region ----------------------------------------------------
    const std::string& ledger = fields[kColLedger];
    const std::string& region = fields[kColRegion];
    if (ledger != "effective" && ledger != "raw") {
      return LedgerError(Code::corrupt, context, cut, record,
                         "unknown ledger " + Quoted(ledger) + " (effective or raw)");
    }
    if (region != "domain" && region != "sector") {
      return LedgerError(Code::corrupt, context, cut, record,
                         "unknown region " + Quoted(region) + " (domain or sector)");
    }
    if (ledger == "raw" && region == "sector") {
      return LedgerError(Code::corrupt, context, cut, record,
                         "ledger raw with region sector: a sector has the effective ledger only");
    }
    std::size_t kind = 0;
    while (ledger != kBlockKinds[kind].ledger || region != kBlockKinds[kind].region) ++kind;

    // --- quantity ---------------------------------------------------------------
    const std::string& quantity = fields[kColQuantity];
    const bool heating = quantity == "heating";
    const bool flux_imbalance = quantity == "magnetic_flux_imbalance";
    std::size_t q = 0;
    if (!heating && !flux_imbalance) {
      while (q < quantity_count && quantities[q].name != quantity) ++q;
      if (q == quantity_count) {
        const std::string hint =
            quantity.compare(0, 4, "tag_") == 0
                ? " (the series has " + FormatU64(quantity_count - kFixedQuantityCount) +
                      " tag(s); tag q is written tag_<q>)"
                : std::string();
        return LedgerError(Code::corrupt, context, cut, record,
                           "unknown quantity " + Quoted(quantity) + hint);
      }
    }

    // --- the interval -----------------------------------------------------------
    Result<double> start = NumberOf(fields, kColStart, "t_start_s", context, cut, record);
    if (!start.ok()) return start.error();
    Result<double> finish = NumberOf(fields, kColFinish, "t_finish_s", context, cut, record);
    if (!finish.ok()) return finish.error();
    if (finish.value() != t_finish_s) {
      return LedgerError(Code::generation_conflict, context, cut, record,
                         "t_finish_s " + fields[kColFinish] + " is not the elapsed time " +
                             Num(t_finish_s) + " s of the cut");
    }
    if (start.value() != t_start_s) {
      return LedgerError(Code::generation_conflict, context, cut, record,
                         "t_start_s " + fields[kColStart] + " is not the elapsed time " + Num(t_start_s) +
                             " s of " +
                             (cut == 0 ? std::string("the cut (the interval of cut 0 has zero length)")
                                       : "the previous cut " + FormatU64(cut - 1)));
    }

    // --- term and value ---------------------------------------------------------
    const std::string& term = fields[kColTerm];
    Result<double> value = NumberOf(fields, kColValue, "value", context, cut, record);
    if (!value.ok()) return value.error();
    const std::string key = ledger + ", " + region + ", " + quantity + ", " + term;
    ++report->rows;
    if (region == "sector") ++out->rows_sector;

    if (heating || flux_imbalance) {
      const bool known = heating ? term == "booked" : (term == "max_relative" || term == "max_drift");
      if (!known) {
        return LedgerError(Code::corrupt, context, cut, record,
                           "unknown term " + Quoted(term) + " of quantity " + Quoted(quantity) +
                               (heating ? " (booked)" : " (max_relative or max_drift)"));
      }
      if (!counted_keys.insert(key).second) {
        return LedgerError(Code::corrupt, context, cut, record,
                           "duplicate row of (ledger, region, quantity, term) = (" + key + ")");
      }
      ++(heating ? report->rows_heating : report->rows_magnetic_flux_imbalance);
      continue;
    }

    std::size_t t = 0;
    while (t < kTermCount && (term != kTerms[t].name || !TermBelongs(kBlockKinds[kind], t))) ++t;
    if (t == kTermCount) {
      return LedgerError(Code::corrupt, context, cut, record,
                         "unknown term " + Quoted(term) + " of region " + region);
    }
    Block& block = out->blocks[kind * quantity_count + q];
    if (block.present[t]) {
      return LedgerError(Code::corrupt, context, cut, record,
                         "duplicate row of (ledger, region, quantity, term) = (" + key + ")");
    }
    block.any = true;
    block.present[t] = true;
    block.value[t] = value.value();
    ++report->rows_replayed;
  }

  // --- completeness -----------------------------------------------------------------
  for (std::size_t kind = 0; kind < kBlockKindCount; ++kind) {
    for (std::size_t q = 0; q < quantity_count; ++q) {
      const Block& block = out->blocks[kind * quantity_count + q];
      const std::string name = std::string("ledger ") + kBlockKinds[kind].ledger + ", region " +
                               kBlockKinds[kind].region + ", quantity " + quantities[q].name;
      if (!block.any) {
        if (kind != kEffectiveDomain) continue;  // an optional block that is absent
        return LedgerError(Code::corrupt, context, cut, name,
                           name + ": no row at all; every array-backed quantity needs the complete "
                                  "effective domain block in every cut");
      }
      for (std::size_t t = 0; t < kTermCount; ++t) {
        if (TermBelongs(kBlockKinds[kind], t) && !block.present[t]) {
          return LedgerError(Code::corrupt, context, cut, name,
                             name + ": term " + Quoted(kTerms[t].name) + " is missing");
        }
      }
      if (cut != 0) continue;
      // Cut 0 closes an interval of zero length: nothing may have changed.
      if (block.value[kTermStart] != block.value[kTermFinish]) {
        return LedgerError(Code::corrupt, context, cut, name,
                           name + ": start " + Num(block.value[kTermStart]) + " differs from finish " +
                               Num(block.value[kTermFinish]) + " although the interval of cut 0 has "
                               "zero length");
      }
      for (std::size_t t = 0; t < kTermCount; ++t) {
        if (TermBelongs(kBlockKinds[kind], t) && kTerms[t].transfer && block.value[t] != 0.0) {
          return LedgerError(Code::corrupt, context, cut, name,
                             name + ": term " + Quoted(kTerms[t].name) + " is " + Num(block.value[t]) +
                                 ", not 0, although the interval of cut 0 has zero length");
        }
      }
    }
  }
  return Status::Ok();
}

// ---------------------------------------------------------------------------
// Sums
// ---------------------------------------------------------------------------
// Compensated summation after Neumaier ("Rundungsfehleranalyse einiger
// Verfahren zur Summation endlicher Summen", ZAMM 54, 1974): the rounding
// error of every addition is recovered exactly and accumulated apart.  The
// library is compiled without value-changing optimizations
// (-fno-fast-math -ffp-contract=off), which this relies on.
class CompensatedSum {
 public:
  void Add(double x) {
    const double t = sum_ + x;
    if (std::fabs(sum_) >= std::fabs(x)) {
      correction_ += (sum_ - t) + x;
    } else {
      correction_ += (x - t) + sum_;
    }
    sum_ = t;
  }
  double Value() const { return sum_ + correction_; }

 private:
  double sum_ = 0.0;
  double correction_ = 0.0;
};

// S and A of one array over one region, in the unit of the array.
struct RegionSums {
  double sum = 0.0;  // S: sum of the elements
  double abs = 0.0;  // A: sum of their absolute values
};
struct ArraySums {
  RegionSums domain;  // all cells
  RegionSums sector;  // cells with j < sector_cells (zero when no sector is defined)
};

// Sum a cell array (k = i*Ntheta + j, angular index fastest) in storage
// order.  `sector_cells` is 0 when the series defines no sector.
ArraySums SumCells(const std::vector<double>& values, std::uint64_t ntheta, std::uint64_t sector_cells) {
  CompensatedSum domain_sum, domain_abs, sector_sum, sector_abs;
  std::uint64_t j = 0;
  for (const double x : values) {
    const double magnitude = std::fabs(x);
    domain_sum.Add(x);
    domain_abs.Add(magnitude);
    if (j < sector_cells) {
      sector_sum.Add(x);
      sector_abs.Add(magnitude);
    }
    if (++j == ntheta) j = 0;
  }
  ArraySums sums;
  sums.domain.sum = domain_sum.Value();
  sums.domain.abs = domain_abs.Value();
  sums.sector.sum = sector_sum.Value();
  sums.sector.abs = sector_abs.Value();
  return sums;
}

// numerator / denominator for 0 <= numerator, 0 <= denominator: 0/0 counts
// as 0, x/0 with x != 0 as 1, and a quotient beyond binary64 as the largest
// finite binary64.
double Quotient(double numerator, double denominator) {
  if (numerator == 0.0) return 0.0;
  if (denominator == 0.0) return 1.0;
  const double quotient = numerator / denominator;
  return std::isfinite(quotient) ? quotient : std::numeric_limits<double>::max();
}

}  // namespace

// ---------------------------------------------------------------------------
// The replay
// ---------------------------------------------------------------------------
Result<ReplayReport> ReplayLedger(const Series& series) {
  const SeriesInfo& info = series.info();
  Context context;
  context.requested = "replay the conservation ledger (" + std::string(kLedgerRevision) + ") of '" +
                      series.bundle().directory() + "'";
  const std::vector<Quantity> quantities = ReplayedQuantities(info);
  const std::size_t quantity_count = quantities.size();
  const std::uint64_t cut_count = series.cut_count();

  ReplayReport report;
  report.cuts = cut_count;
  report.intervals = cut_count == 0 ? 0 : cut_count - 1;

  // --- the sector: run_sector_cells of config.txt ----------------------------------
  // Its absence is an error only when a ledger.tsv has sector rows, so the
  // reason is kept and raised below.
  std::string sector_problem;
  {
    Result<TextPtr> text = series.Config();
    if (!text.ok()) return text.error();
    Result<Metadata> config = ParseMetadata(*text.value());
    if (!config.ok()) {
      Where where;
      where.file = "config.txt";
      return WithContext(config.error(), kOperation, context.requested, where);
    }
    if (!config.value().Has(kSectorCellsKey)) {
      sector_problem = "config.txt has no key " + std::string(kSectorCellsKey);
    } else {
      Result<std::uint64_t> count = config.value().GetU64(kSectorCellsKey);
      if (!count.ok()) {
        sector_problem = std::string(kSectorCellsKey) + " of config.txt is not a decimal count (" +
                         count.error().detail + ")";
      } else if (count.value() < 1 || count.value() > info.ntheta) {
        sector_problem = std::string(kSectorCellsKey) + " = " + FormatU64(count.value()) +
                         " of config.txt is outside 1 .. Ntheta = " + FormatU64(info.ntheta);
      } else {
        report.sector_defined = true;
        report.sector_angular_cells = count.value();
      }
    }
  }

  // --- one window over every cut ---------------------------------------------------
  // Cover(t_first, t_last) selects all cuts; for a series of one cut it is
  // the final-state window.  Arrays and ledgers read through the window are
  // hash-checked (and the arrays content-checked) before they are handed out.
  Uses uses;
  for (const Quantity& quantity : quantities) uses.arrays.push_back(quantity.array);
  Result<Window> covered = series.Cover(info.coverage_begin_s, info.coverage_end_s, uses);
  if (!covered.ok()) return covered.error();
  const Window& window = covered.value();

  // --- pass 1: every ledger.tsv, before any array is read --------------------------
  std::vector<CutLedger> ledgers(static_cast<std::size_t>(cut_count));
  double previous_s = 0.0;
  for (std::uint64_t k = 0; k < cut_count; ++k) {
    Result<CutInfo> cut = window.Cut(k);
    if (!cut.ok()) return cut.error();
    const double finish_s = cut.value().elapsed_s;
    Result<TextPtr> text = window.Ledger(k);
    if (!text.ok()) return text.error();
    CutLedger& ledger = ledgers[static_cast<std::size_t>(k)];
    const Status parsed = ParseCutLedger(*text.value(), k, k == 0 ? finish_s : previous_s, finish_s,
                                         quantities, context, &ledger, &report);
    if (!parsed.ok()) return parsed.error();
    report.rows_sector += ledger.rows_sector;
    if (ledger.rows_sector > 0 && !report.sector_defined) {
      Where where;
      where.file = "config.txt";
      where.record = kSectorCellsKey;
      where.cut = static_cast<std::int64_t>(k);
      return MakeArchiveError(Code::corrupt, kOperation, context.requested,
                              "ledger.tsv of cut " + FormatU64(k) + " has " +
                                  FormatU64(ledger.rows_sector) + " sector row(s), but " + sector_problem +
                                  ", so the cells of the sector are not defined",
                              where);
    }
    previous_s = finish_s;
  }

  // --- pass 2: sum the arrays, one at a time ---------------------------------------
  std::vector<ReplaySeries> entries(kBlockKindCount * quantity_count);
  for (std::size_t kind = 0; kind < kBlockKindCount; ++kind) {
    for (std::size_t q = 0; q < quantity_count; ++q) {
      ReplaySeries& entry = entries[kind * quantity_count + q];
      entry.ledger = kBlockKinds[kind].ledger;
      entry.region = kBlockKinds[kind].region;
      entry.quantity = quantities[q].name;
      entry.array = quantities[q].array;
    }
  }
  const std::uint64_t cell_count = info.nr * info.ntheta;
  std::vector<ArraySums> previous(quantity_count), current(quantity_count);
  for (std::uint64_t k = 0; k < cut_count; ++k) {
    for (std::size_t q = 0; q < quantity_count; ++q) {
      // The array lives only inside this block: after the sums are taken
      // nothing of it is kept (the reader's cache is off, see the header).
      Result<ArrayPtr> array = window.Read(k, quantities[q].array);
      if (!array.ok()) return array.error();
      Where where;
      where.file = CutRecordPath(k, quantities[q].array + ".bin");
      where.cut = static_cast<std::int64_t>(k);
      const std::vector<double>* values = array.value()->f64();
      if (values == nullptr || values->size() != cell_count) {
        return MakeArchiveError(Code::corrupt, kOperation, context.requested,
                                "array " + quantities[q].array + " of cut " + FormatU64(k) +
                                    " is not a binary64 cell array of " + FormatU64(cell_count) + " elements",
                                where);
      }
      const ArraySums sums = SumCells(*values, info.ntheta, report.sector_angular_cells);
      if (!std::isfinite(sums.domain.sum) || !std::isfinite(sums.domain.abs) ||
          !std::isfinite(sums.sector.sum) || !std::isfinite(sums.sector.abs)) {
        return MakeArchiveError(Code::nonphysical, kOperation, context.requested,
                                "the sum of array " + quantities[q].array + " of cut " + FormatU64(k) +
                                    " overflows binary64",
                                where);
      }
      current[q] = sums;
      ++report.arrays_summed;
      report.bytes_summed += cell_count * 8;
    }

    const CutLedger& ledger = ledgers[static_cast<std::size_t>(k)];
    for (std::size_t kind = 0; kind < kBlockKindCount; ++kind) {
      const BlockKind& block_kind = kBlockKinds[kind];
      for (std::size_t q = 0; q < quantity_count; ++q) {
        const Block& block = ledger.blocks[kind * quantity_count + q];
        if (!block.any) continue;
        ReplaySeries& entry = entries[kind * quantity_count + q];
        ++entry.blocks;

        // Booked inventory against the sum of the stored array.
        const auto disagreement = [&](std::size_t term, const RegionSums& sums, std::uint64_t array_cut) {
          const double value = Quotient(std::fabs(block.value[term] - sums.sum), sums.abs);
          if (entry.blocks == 1 && term == kTermFinish) {
            entry.max_inventory_disagreement = value;
            entry.max_inventory_cut = k;
          } else if (value > entry.max_inventory_disagreement) {
            entry.max_inventory_disagreement = value;
            entry.max_inventory_cut = k;
          }
          InventoryRecord& worst = report.max_inventory_disagreement;
          if (!worst.evaluated || value > worst.value) {
            worst.evaluated = true;
            worst.value = value;
            worst.ledger = block_kind.ledger;
            worst.region = block_kind.region;
            worst.quantity = quantities[q].name;
            worst.cut = k;
            worst.term = kTerms[term].name;
            worst.array_cut = array_cut;
            worst.booked = block.value[term];
            worst.summed = sums.sum;
            worst.scale = sums.abs;
          }
        };
        const RegionSums& now = block_kind.sector ? current[q].sector : current[q].domain;
        disagreement(kTermFinish, now, k);
        if (k == 0) continue;  // no interval ends at cut 0
        const RegionSums& before = block_kind.sector ? previous[q].sector : previous[q].domain;
        disagreement(kTermStart, before, k - 1);

        // Closure of the interval (k-1, k]: change of the summed array
        // against the booked transfers, over the sum of the absolute operands.
        CompensatedSum residual, scale;
        residual.Add(now.sum);
        residual.Add(-before.sum);
        scale.Add(now.abs);
        scale.Add(before.abs);
        for (std::size_t t = 0; t < kTermCount; ++t) {
          if (!kTerms[t].transfer || !TermBelongs(block_kind, t)) continue;
          residual.Add(-block.value[t]);
          scale.Add(std::fabs(block.value[t]));
        }
        if (!std::isfinite(residual.Value()) || !std::isfinite(scale.Value())) {
          return LedgerError(Code::nonphysical, context, k,
                             std::string("ledger ") + block_kind.ledger + ", region " + block_kind.region +
                                 ", quantity " + quantities[q].name,
                             "the sums of the closure of quantity " + quantities[q].name +
                                 " overflow binary64");
        }
        const double closure = Quotient(std::fabs(residual.Value()), scale.Value());
        ++report.closures;
        ++entry.intervals;
        if (entry.intervals == 1 || closure > entry.max_closure) {
          entry.max_closure = closure;
          entry.max_closure_cut = k;
        }
        ClosureRecord& worst = report.max_closure;
        if (!worst.evaluated || closure > worst.value) {
          worst.evaluated = true;
          worst.value = closure;
          worst.ledger = block_kind.ledger;
          worst.region = block_kind.region;
          worst.quantity = quantities[q].name;
          worst.cut = k;
          worst.signed_residual = residual.Value();
          worst.scale = scale.Value();
        }
      }
    }
    previous.swap(current);
  }

  for (const ReplaySeries& entry : entries) {
    if (entry.blocks > 0) report.series.push_back(entry);
  }
  return report;
}

}  // namespace amhd_inspect
