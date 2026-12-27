// apps/replay_ledger.hpp -- independent replay of the conservation ledger of
// a sealed `amhd-series-1` archive (amhd-inspect --replay-ledger).
//
// The replay is made FROM THE ARCHIVE ALONE and uses the read-only reader
// only (amps_mhd/reader.hpp): it sums the stored cell arrays itself and
// checks that the change between two consecutive cuts equals the transfers
// and sources booked in the later cut's ledger.tsv.  It links nothing of the
// writer or the solver and never writes a file.
//
// ---------------------------------------------------------------------------
// The table it reads: ledger.tsv, producer's table revision `amhd-ledger-1`
// ---------------------------------------------------------------------------
// The archive layer itself checks ledger.tsv as a table only (header, equal
// field counts, no empty field; schema.hpp).  Revision `amhd-ledger-1` is LONG
// FORM, one value per row, with exactly this tab-separated header:
//
//   revision ledger region quantity unit t_start_s t_finish_s term value
//
//   revision    the literal `amhd-ledger-1` in every row
//   ledger      `effective` or `raw`
//   region      `domain` (all cells) or `sector` (the cells whose angular
//               index j is below the count `run_sector_cells` of config.txt;
//               cell k = i*Ntheta + j, angular index fastest).  A sector has
//               the effective ledger only.
//   quantity    replayed, with the stored array it is summed from:
//                 mass -> mass, pr -> pr, ptheta -> ptheta, lz -> lz,
//                 etot -> etot, flux_phi -> flux_phi,
//                 tag_<q> -> tag_mass_<q> for every tag q of the series
//                 (q = 0, 1, ... in the order of SeriesInfo::tag_names);
//               counted but NOT replayed: `heating`, `magnetic_flux_imbalance`
//   unit        a token; not interpreted
//   t_start_s   elapsed time [s] of the previous cut (of this cut for cut 0)
//   t_finish_s  elapsed time [s] of this cut
//   term        region domain: start, finish, inflow_inner, inflow_outer,
//               inflow_lower, inflow_upper, source, equilibrium, residual,
//               cumulative_residual, cumulative_scale
//               region sector: start, finish, boundary, source, equilibrium,
//               residual, cumulative_residual, cumulative_scale
//               quantity heating: booked
//               quantity magnetic_flux_imbalance: max_relative, max_drift
//   value       the term, in `unit`
// The three numbers are the canonical text of a finite binary64 (FormatF64)
// and are read with the codec's strict parser (ParseF64).
//
// Meaning: over the interval from the previous cut to this cut
//   finish - start = (the four inflows, or boundary) + source + equilibrium
//                    + residual
// where start and finish are the sums of the stored array over the region.
// The raw ledger books the same inventory with another split of the right
// hand side, so it has to close as well.
//
// ---------------------------------------------------------------------------
// What is computed
// ---------------------------------------------------------------------------
// For every cut k = 0 .. N-1, every (ledger, region) present and every
// replayed quantity, with
//   S_k  the sum of the array over the cells of the region, by compensated
//        (Neumaier) summation in storage order,
//   A_k  the same sum of the absolute values,
//   T    the sum of the transfer terms of cut k's block (the four inflows or
//        `boundary`, plus `source` and `equilibrium`):
//   inventory disagreement  |finish - S_k| / A_k   and, for k >= 1,
//                           |start - S_{k-1}| / A_{k-1}
//   closure (k >= 1)        |S_k - S_{k-1} - T|
//                           / (A_k + A_{k-1} + sum of |each transfer term|)
// All three are dimensionless.  A quotient 0/0 counts as 0 and x/0 with
// x != 0 as 1; a quotient that overflows binary64 is reported as the largest
// finite binary64.  `residual`, `cumulative_residual` and `cumulative_scale`
// are required and parsed but enter no quotient: the closure is the tool's
// own measure of what the producer calls the residual.
//
// ---------------------------------------------------------------------------
// Failure behaviour (Result, never an exception except std::bad_alloc)
// ---------------------------------------------------------------------------
// Every error names the cut ordinal, the file and what is wrong.  Every
// ledger.tsv is read and checked BEFORE the first array is summed.
//   unsupported          the header is not the header above, or a row carries
//                        another revision token
//   corrupt              the table breaks a rule of the revision: unknown
//                        ledger, region, quantity or term token; raw ledger of
//                        a sector; a tag index the series does not have; a
//                        number that is not canonical; a duplicated (ledger,
//                        region, quantity, term); a missing term (every
//                        replayed quantity needs the complete effective
//                        domain block in every cut, and a raw domain or
//                        effective sector block that is present must be
//                        complete); in cut 0 a start that differs from the
//                        finish or a transfer term that is not zero; sector
//                        rows while config.txt has no usable
//                        `run_sector_cells` (absent, not a decimal count, or
//                        outside 1 .. Ntheta)
//   generation_conflict  the interval of a row is not the interval of its
//                        cut: t_finish_s differs from the cut's elapsed_s, or
//                        t_start_s from the previous cut's (bitwise equal
//                        numbers are required, apart from the sign of zero)
//   nonphysical          a sum that overflows binary64
// plus every error of the reader (hash mismatch, non-finite element, ...).
//
// Memory: one decoded array at a time.  Each array is hash-checked by the
// reader, summed once and released; only its sums (four numbers) are kept,
// for the current and the previous cut.  The caller should open the series
// with ReaderOptions::cache_bytes = 0 so that the reader keeps no array
// either.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "amps_mhd/reader.hpp"

namespace amhd_inspect {

// The only table revision this replay implements.
inline constexpr const char* kLedgerRevision = "amhd-ledger-1";
// Its header line, without the terminating LF.
inline constexpr const char* kLedgerHeader =
    "revision\tledger\tregion\tquantity\tunit\tt_start_s\tt_finish_s\tterm\tvalue";
// Key of config.txt: number of angular cells of the sector, 1 .. Ntheta.
inline constexpr const char* kSectorCellsKey = "run_sector_cells";

// The largest closure and where it occurs.  Dimensionless `value`;
// `signed_residual` and `scale` are in the unit of the quantity.
struct ClosureRecord {
  bool evaluated = false;        // false: the series has no interval (one cut)
  double value = 0.0;            // |signed_residual| / scale (0/0 = 0)
  std::string ledger;            // "effective" or "raw"
  std::string region;            // "domain" or "sector"
  std::string quantity;          // "mass", ..., "tag_0", ...
  std::uint64_t cut = 0;         // ordinal k of the later cut of the interval
  double signed_residual = 0.0;  // S_k - S_{k-1} - T
  double scale = 0.0;            // A_k + A_{k-1} + sum of |each transfer term|
};

// The largest disagreement between a booked inventory (term `start` or
// `finish`) and the sum of the stored array, and where it occurs.
struct InventoryRecord {
  bool evaluated = false;        // always true after a successful replay
  double value = 0.0;            // |booked - summed| / scale, dimensionless
  std::string ledger;
  std::string region;
  std::string quantity;
  std::uint64_t cut = 0;         // cut whose ledger.tsv holds the term
  std::string term;              // "start" or "finish"
  std::uint64_t array_cut = 0;   // cut whose array was summed: cut, or cut-1 for start
  double booked = 0.0;           // the value of the term in ledger.tsv
  double summed = 0.0;           // S of the stored array over the region
  double scale = 0.0;            // A of the stored array over the region
};

// Result of one (ledger, region, quantity) over the whole series.
struct ReplaySeries {
  std::string ledger;
  std::string region;
  std::string quantity;
  std::string array;                           // stored array, e.g. "tag_mass_0"
  std::uint64_t blocks = 0;                    // cuts whose ledger.tsv holds the block
  std::uint64_t intervals = 0;                 // closures evaluated (blocks of cuts >= 1)
  double max_closure = 0.0;                    // valid when intervals > 0
  std::uint64_t max_closure_cut = 0;           // later cut of that interval
  double max_inventory_disagreement = 0.0;     // valid when blocks > 0
  std::uint64_t max_inventory_cut = 0;         // cut whose ledger.tsv holds the term
};

struct ReplayReport {
  std::uint64_t cuts = 0;                      // N
  std::uint64_t intervals = 0;                 // N - 1 intervals between consecutive cuts
  std::uint64_t closures = 0;                  // closures evaluated, all blocks and intervals
  std::uint64_t rows = 0;                      // data rows of every ledger.tsv
  std::uint64_t rows_replayed = 0;             // rows of the array-backed quantities
  std::uint64_t rows_heating = 0;              // counted, not replayed
  std::uint64_t rows_magnetic_flux_imbalance = 0;  // counted, not replayed
  std::uint64_t rows_sector = 0;               // rows with region `sector`
  bool sector_defined = false;                 // config.txt holds a usable run_sector_cells
  std::uint64_t sector_angular_cells = 0;      // its value (cells with j below it), else 0
  std::uint64_t arrays_summed = 0;             // array records read and hash-checked
  std::uint64_t bytes_summed = 0;              // their size
  ClosureRecord max_closure;
  InventoryRecord max_inventory_disagreement;
  // Every (ledger, region, quantity) present in at least one cut, ordered by
  // ledger (effective, raw), region (domain, sector) and quantity (series
  // order: mass, pr, ptheta, lz, etot, flux_phi, tag_0, ...).
  std::vector<ReplaySeries> series;
};

// Replay the ledger of every cut of `series` (see the header comment).  The
// first failure ends the replay; nothing is reported for a series that fails.
AMPS::MHD::Result<ReplayReport> ReplayLedger(const AMPS::MHD::Archive::Series& series);

}  // namespace amhd_inspect
