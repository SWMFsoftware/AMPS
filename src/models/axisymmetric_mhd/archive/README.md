# Portable archive layer (`amhd-series-1`)

File-format codec, transactional writer, strict read-only reader, inspection
tool and tests for the frozen series of the axisymmetric MHD library, written
from `../AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md`, Appendix C1, C2, the
`open`/`cover` part of C3, C5 (container only) and the archive rows of E2-E4.
The layer is independent of the solver: it links nothing of it and no test
here says anything about solver physics. All test archives are format
fixtures generated from a key; none of them is validation evidence.

Namespace `AMPS::MHD::Archive`. C++17, POSIX (Linux). No global mutable state,
no singleton, nothing executable is ever deserialized.

## Contents

| File | Content |
|---|---|
| `include/amps_mhd/schema.hpp` | Codec API: limits, canonical numbers, strict metadata parser, inventory rows, digests, little-endian encoders, the closed schema `amhd-series-1` (root, cut, normative records, lineage rules). |
| `include/amps_mhd/reader.hpp` | Read-only reader: `Bundle`, `Series`, `Window`, recomputed `Geometry`, flux imbalance, `VerifyAll`. |
| `include/amps_mhd/writer.hpp` | Transactional writer: `BundleWriter` (generic sealed bundle), `SeriesWriter` (`amhd-series-1`). |
| `src/codec.cpp` | The codec. Opens no file. |
| `src/reader.cpp` | The reader. No-follow POSIX reads, size check before allocation, hash before decode. |
| `src/writer.cpp` | The writer. Temporary sibling directory, sync, re-read, seal, rename without replacement. |
| `apps/inspect.cpp` | `amhd-inspect`: options, the three modes, the reports. Links the reader only. |
| `apps/replay_ledger.hpp`, `apps/replay_ledger.cpp` | The ledger replay of `amhd-inspect --replay-ledger`: table revision `amhd-ledger-1`, compensated sums, closure. Reader and codec only. |
| `tests/check_reader_independence.sh` | `nm` proof that reader, codec and `amhd-inspect` hold no writer symbol (with controls). |
| `tests/check_sources.sh` | No AMPS placeholder token, no trailing whitespace, UTF-8 (with a self-test). |
| `tests/test_support.hpp` | Check reporting, file helpers, tree digest, child-process runner. |
| `tests/fixture_values.hpp` | Keyed deterministic fixture values (standard library only). |
| `tests/fixture_writer.hpp` | Writes the fixture through the production writer. |
| `tests/forge.hpp` | Independent re-implementation of all digest rules on strings; builds self-consistent forged archives. |
| `tests/make_fixture.cpp` | `amhd-archive-make-fixture`: the writer side as a separate program. |
| `tests/test_sha256.cpp` | SHA-256 known answers. |
| `tests/test_codec.cpp` | Codec rules. |
| `tests/test_roundtrip.cpp` | Write and read back bit for bit; geometry; cache; second schema. |
| `tests/test_negative.cpp` | The reader refusing damaged, forged and unsealed archives. |
| `tests/test_coverage.cpp` | Time-window semantics. |
| `tests/test_transaction.cpp` | Publish without replacement, failures, crash, writer validation. |
| `tests/test_reader_only.cpp` | A program linked against the reader only. |
| `tests/test_inspect.cpp` | `amhd-inspect` exit statuses, report, read-only behaviour. |
| `tests/test_replay_ledger.cpp` | `amhd-inspect --replay-ledger` on ledgers that close by construction and on defective ones. |

SHA-256 itself is `../src/sha256.cpp` of the library (not modified here); it
is compiled into `amhd_archive_codec` so that the archive libraries do not
depend on `amhd_common`.

## Format

### Sealed bundle (generic layer)

```text
<directory>/
  <payload files>   every one listed in index.tsv
  index.tsv         inventory
  <root>.txt        root metadata: at least schema= and index_digest=
  SEALED            64 lowercase hex characters + LF
```

* identity = SHA-256 of the exact bytes of the root metadata file;
* `SEALED` = identity + LF;
* `index_digest` = SHA-256 of the exact bytes of `index.tsv`;
* each inventory row carries the SHA-256 and the byte count of its file.

A series is a bundle with root `series.txt` and schema `amhd-series-1`. Any
other schema token and root file name give another bundle with its own
identity; this is what a restart payload (C5) can use. The test
`second_schema.*` in `test_roundtrip` writes and reads `amhd-checkpoint-1`
with root `checkpoint.txt` and shows that neither kind opens as the other.
The content rules of a restart payload are not defined here.

### Metadata files (`series.txt`, `epoch.txt`, any `meta` record)

`key=value` lines; LF after every line including the last; no CR anywhere;
keys `[A-Za-z_][A-Za-z0-9_]*`, unique, strictly ascending bytewise; values are
UTF-8 without control characters and without leading or trailing space; no
blank line, no comment, no byte-order mark. Integers are `0|[1-9][0-9]*` up to
2^64-1. Floating numbers are exactly the C-locale `%.17g` rendering of a
finite binary64 value. Vector components are separated by exactly one space.

### `index.tsv`

Header `path kind dtype shape unit bytes sha256` separated by tabs; one row
per payload file, seven non-empty tab-separated fields, LF terminated, rows in
strictly ascending bytewise order of `path`.

| Field | Rule |
|---|---|
| `path` | relative, `/` separated, components of `[A-Za-z0-9._-]`, not empty, not `.` or `..`, at most 255 bytes and 8 components; never `index.tsv`, `SEALED` or the root name |
| `kind` | `array`, `meta`, `table`, `config` |
| `dtype` | `f64`, `u64`, `u32`, `u8` for arrays; `utf8` for text |
| `shape` | comma-separated positive extents, C order, last index fastest; `-` for text |
| `unit` | ASCII without blanks; `1` for a pure number; `-` for text |
| `bytes` | exact file size; for arrays the product of the extents times the element size, computed with overflow checks |
| `sha256` | 64 lowercase hex characters |

Arrays are raw little-endian IEEE-754 binary64 or unsigned integers in `.bin`
files. `meta` and `config` records end in `.txt`, `table` records in `.tsv`.

### `series.txt` (closed key set, 27 keys)

`basis`, `capabilities`, `clock`, `code_revision`, `code_tree_digest`,
`compiler`, `composition`, `config_digest`, `conversion`, `coverage_begin_s`,
`coverage_end_s`, `cuts`, `dimensions`, `eos`, `frame`, `gamma`, `geometry`,
`handedness`, `index_digest`, `mu0_H_m`, `origin`, `potential`, `run_id`,
`schema`, `tag_names`, `triad`, `units`.

Fixed tokens: `schema=amhd-series-1`, `units=SI`,
`geometry=spherical-axisymmetric`, `basis=spherical-orthonormal-1`,
`conversion=fixed-inertial-1`, `handedness=right`. `dimensions` is
`Nr Ntheta`. `triad` is the rotation Q in row-major order; column j is solver
axis j in the declared common frame; Q^T Q = I and det Q = +1 are required
within 1e-12. `gamma` > 1, `mu0_H_m` > 0 [H/m]. `coverage_begin_s` and
`coverage_end_s` must equal the elapsed times of the first and last cut.
`config_digest` must equal the SHA-256 of `config.txt`.

### Records of a series (closed set)

```text
config.txt                       config  resolved configuration, key=value, with a schema= key
grid/r_face_m.bin                f64 (Nr+1)      m    strictly increasing, > 0
grid/theta_face_rad.bin          f64 (Ntheta+1)  rad  strictly increasing in [0, pi]
epochs/NNNNNNNNNN/epoch.txt      meta
epochs/NNNNNNNNNN/<name>.bin     arrays below
epochs/NNNNNNNNNN/ledger.tsv     table
tracks/surfaces.tsv              table, optional
tracks/limits.tsv                table, optional
```

Cell shape is `(Nr, Ntheta)` with the angular index fastest (`k = i*Ntheta + j`).

| Record | dtype | shape | unit | |
|---|---|---|---|---|
| `mass` | f64 | Nr,Ntheta | `kg` | required |
| `pr`, `ptheta` | f64 | Nr,Ntheta | `kg.m/s` | required |
| `lz` | f64 | Nr,Ntheta | `kg.m2/s` | required |
| `etot` | f64 | Nr,Ntheta | `J` | required |
| `flux_r` | f64 | Nr+1,Ntheta | `Wb` | required |
| `flux_theta` | f64 | Nr,Ntheta+1 | `Wb` | required |
| `flux_phi` | f64 | Nr,Ntheta | `Wb` | required |
| `tag_mass_<q>` | f64 | Nr,Ntheta | `kg` | required for q = 0 .. number of tag names - 1 |
| `region`, `valid` | u8 | Nr,Ntheta | `1` | required; region 0..5, valid 0 or 1 |
| `flags` | u32 | Nr,Ntheta | `1` | required |
| `rho` | f64 | Nr,Ntheta | `kg/m3` | optional cache |
| `p` | f64 | Nr,Ntheta | `Pa` | optional cache |
| `div_v` | f64 | Nr,Ntheta | `1/s` | optional cache |
| `heat` | f64 | Nr,Ntheta | `W/m3` | optional cache |
| `div_B` | f64 | Nr,Ntheta | `T/m` | optional cache |
| `v` | f64 | Nr,Ntheta,3 | `m/s` | optional cache |
| `B` | f64 | Nr,Ntheta,3 | `T` | optional cache |

### `epoch.txt` (closed key set, 16 keys)

`accepted_steps`, `capability_mask`, `cfl`, `dt_s`, `elapsed_s`,
`fallbacks_total`, `generation`, `grid_digest`, `max_div_b_residual`,
`min_p_Pa`, `min_rho_kg_m3`, `ordinal`, `origin`, `predecessor_digest`,
`rejections_total`, `scope`.

### Digests and lineage

* cut digest = SHA-256 of the cut's index rows, in sorted order, each with its
  terminating LF (the rows whose path starts with `epochs/NNNNNNNNNN/`);
* grid digest = SHA-256 of the index rows whose path starts with `grid/`, the
  same rule;
* cut 0 has ordinal 0 and the zero digest as predecessor; cut k names the cut
  digest of cut k-1;
* elapsed time, generation and accepted step count increase strictly;
  cumulative fallback and rejection counts do not decrease; every cut names
  the same grid digest and the same origin as the series.

## Reader

```cpp
#include "amps_mhd/reader.hpp"
using namespace AMPS::MHD::Archive;

Result<Series> opened = Series::Open(directory, expected_digest, "amhd-series-1");
Result<Window> window = opened.value().Cover(begin_s, end_s, Uses{{"magnetic"}, {"rho"}, ""});
Result<ArrayPtr> mass = window.value().Read(ordinal, "mass");     // hash-checked first
Status gate = window.value().CheckFluxImbalance(ordinal, limit);  // caller's limit
Result<VerifyReport> all = opened.value().VerifyAll(VerifyOptions());
```

`Series::Open` verifies, in this order and before it returns anything: the
directory is a real directory, not a symbolic link, not an in-progress name
and holds `SEALED`; the seal equals the SHA-256 of `series.txt`; that identity
equals the caller's out-of-band `expected_digest`; strict root metadata and
schema; the index digest and every inventory rule; that the directory tree is
exactly the inventory (no missing file, no unindexed file or directory, no
symbolic link or special file anywhere, sizes equal); the closed record set;
`config.txt`; the grid; every `epoch.txt` and the whole lineage. Cut arrays,
ledgers and track tables are hash-checked when first selected, before any
data is handed out, and all of them by `VerifyAll`.

`Cover(begin_s, end_s, uses)`: cut k supports `[t_k, t_{k+1})`. A window
`[b, e)` needs `t_0 <= b < e <= t_last` and selects the cuts from the last one
at or before `b` to the first one at or after `e`. `[t, t)` is accepted only
for `t = t_last` (the final state). Every selected cut must provide each
capability, array and scope listed in `uses`, and its files must still be
present with the inventoried sizes. A window keeps the reader state alive and
serves only its own cuts.

Geometry (volumes, three face areas) is recomputed from the stored face
coordinates with formulas written here from section 5 of the proposal.
Flux imbalance per cell is `|S| / A` with
`S = [F_r(i+1,j) - F_r(i,j)] + [F_theta(i,j+1) - F_theta(i,j)]` and
`A` the sum of the four absolute values; the limit is supplied by the caller.

Arrays are immutable objects behind `std::shared_ptr<const Array>`. Each
reader owns one cache bounded by `ReaderOptions::cache_bytes` (least recently
used entries are dropped; an array larger than the bound is not kept) and
protected by its own mutex. `ReaderOptions::max_array_bytes` bounds what an
inventory can make the reader allocate.

The reader calls no function that modifies the file system.

## Writer

```cpp
#include "amps_mhd/writer.hpp"
using namespace AMPS::MHD::Archive;

Result<SeriesWriter> writer = SeriesWriter::Create(target, header, config_text, r_face_m, theta_face_rad);
Status s = writer.value().AppendCut(cut_header, {ArrayRef::F64("mass", {nr, ntheta}, "kg", mass), ...}, ledger_tsv);
s = writer.value().AddTrackTable("surfaces", surfaces_tsv);   // optional
Result<std::string> identity = writer.value().Publish();
```

1. `Create` makes a fresh sibling `<target>.amhd-partial.<16 hex>` with
   `mkdir` (an existing name is never reused); the target must not exist.
2. Every record goes to a new file (`O_EXCL`), is synced and closed.
3. `Publish` checks that the temporary tree is exactly the inventory, re-reads
   every file and compares size and SHA-256, writes `index.tsv`, the root and
   `SEALED` (each synced and read back) and syncs every directory.
4. The temporary directory is renamed to the target in the same parent
   directory with `renameat2(RENAME_NOREPLACE)`. Where the kernel or file
   system does not offer it (ENOSYS, EINVAL, EOPNOTSUPP) the fallback is
   `mkdir(target)` as an exclusive claim followed by `rename` onto the empty
   directory this writer just created. `WriterOptions::publish =
   PublishMethod::mkdir_claim` forces the fallback (used by the tests).
5. Any failed call poisons the writer: the temporary directory is removed,
   every later call returns the first error, nothing is published.
   Destroying or abandoning an unpublished writer removes the temporary
   directory.

`AppendCut` accepts cuts only in order (ordinal = number of cuts so far),
enforces the lineage rules against the previous cut, the normative names,
dtypes, shapes and units of `spherical-axisymmetric`, finite elements, region
and validity ranges, and computes predecessor and grid digests itself.

## Error classes

Every failure is a `Status`/`Result` with a class, the operation, and a detail
of the form `requested: ...; problem: ...; file: ...; record: ...; cut: ...`.

| Class | Meaning here |
|---|---|
| `corrupt` | bytes malformed, hash or size mismatch, tree differs from the inventory, closed record or key set violated |
| `generation_conflict` | well-formed and hash-consistent, but not the requested identity or lineage: identity differs from the expected digest, predecessor chain, non-increasing time, generation or step count, other grid or origin, ordinal differing from its directory; in the writer a cut appended out of order |
| `unsupported` | unknown schema version or enumeration token; required schema other than `amhd-series-1`; array larger than `max_array_bytes` |
| `invalid_input` | unusable request: malformed expected digest, directory without `SEALED` or with the in-progress infix, empty or reversed interval, array name not in the schema; in the writer any value the format cannot hold and a target that exists |
| `missing_coverage` | interval, capability, array, scope or cut not available; cut outside the window; cut files removed or resized after `Open` |
| `nonphysical` | non-finite array element, state diagnostics out of range, `gamma <= 1`, `mu0 <= 0`, grid coordinates not monotone or out of range, flux imbalance above the caller's limit, flux sums overflowing binary64 |
| `io_failure` | the operating system refused the operation (missing directory, permission, write failure) |

In the writer a codec `corrupt` becomes `invalid_input` (the caller's value is
unusable; nothing stored is damaged).

## `amhd-inspect`

```text
amhd-inspect --series <dir>/series.txt --print-identity
amhd-inspect --series <dir>/series.txt --expected-digest <hex> --verify-all
             [--report <file.json>] [--max-flux-imbalance <x>]
amhd-inspect --series <dir>/series.txt --expected-digest <hex> --replay-ledger
             [--report <file.json>] [--max-ledger-closure <x>]
```

Exactly one of the three modes is required. Exit status 0: verified. 1:
missing or invalid data, or a gate that was applied and not met (the report,
if asked for, is still written and holds the error). 2: usage error, or the
report cannot be written. The tool links the reader only and never writes
into the archive: a report path inside the archive (after resolving symbolic
links) is refused, and an existing report is never overwritten.

`--print-identity` opens the archive under its own SHA-256, runs the complete
verification and prints the identity and a newline, nothing else. It answers
"what is the identity of this intact archive"; it cannot answer "is this the
archive I was told to use". `--verify-all` and `--replay-ledger` therefore
require `--expected-digest`.

Every JSON report has `tool`, `mode`, `series`, `expected_digest`, `status`
(`PASS` or `FAIL`), `error` (null or code, operation, detail), `identity`,
`schema`, `run_id`, `cuts`, `grid` and `not_evaluated`, which lists what the
tool did not check. Mode `verify-all` adds `records_verified`,
`bytes_verified`, `flux_imbalance` (gate `applied` or `not_applied`, limit,
worst cell) and `cut_reports`.

### `--replay-ledger`: the independent replay of the conservation ledger

The mode re-adds the ledger from the archive alone. It reads every
`ledger.tsv` as the producer's table revision `amhd-ledger-1`, sums the
stored cell arrays itself and checks that the change between two consecutive
cuts equals the transfers and sources booked in the later cut. It reads and
hash-checks only what it needs (`config.txt`, every `ledger.tsv`, the summed
arrays); it does not replace `--verify-all`.

Table revision `amhd-ledger-1` is long form, one value per row, with exactly
this tab-separated header:

```text
revision ledger region quantity unit t_start_s t_finish_s term value
```

| Column | Rule |
|---|---|
| `revision` | `amhd-ledger-1` in every row; any other token, or another header, is `unsupported` |
| `ledger` | `effective` or `raw` |
| `region` | `domain` (all cells) or `sector` (the cells with angular index `j` below `run_sector_cells` of `config.txt`, a decimal count in 1 .. Ntheta); a sector has the effective ledger only |
| `quantity` | replayed, summed from the array of the same name: `mass`, `pr`, `ptheta`, `lz`, `etot`, `flux_phi`; `tag_<q>` from `tag_mass_<q>` for every tag of the series. Counted but not replayed: `heating`, `magnetic_flux_imbalance` |
| `unit` | a token; not interpreted |
| `t_start_s`, `t_finish_s` | canonical binary64 text; exactly the elapsed time of the previous cut and of this cut; both the time of the cut for cut 0 |
| `term` | domain: `start`, `finish`, `inflow_inner`, `inflow_outer`, `inflow_lower`, `inflow_upper`, `source`, `equilibrium`, `residual`, `cumulative_residual`, `cumulative_scale`; sector: `boundary` in place of the four inflows; `heating`: `booked`; `magnetic_flux_imbalance`: `max_relative`, `max_drift` |
| `value` | canonical text of a finite binary64 |

For every cut `k`, every ledger and region present and every replayed
quantity, with `S_k` the sum of the array over the cells of the region
(compensated Neumaier summation in storage order), `A_k` the same sum of the
absolute values and `T` the sum of the transfer terms (the four inflows or
`boundary`, plus `source` and `equilibrium`):

```text
inventory disagreement   |finish - S_k| / A_k          and, for k >= 1,   |start - S_(k-1)| / A_(k-1)
closure (k >= 1)         |S_k - S_(k-1) - T| / (A_k + A_(k-1) + sum of |each transfer term|)
```

`0/0` counts as 0 and `x/0` as 1. In cut 0 the start must equal the finish
and every transfer term must be 0. Every replayed quantity needs the complete
effective domain block in every cut; a raw domain or effective sector block
that is present must be complete; a duplicated (ledger, region, quantity,
term) is refused. All tables are checked before the first array is read, and
every failure names the cut. `residual`, `cumulative_residual` and
`cumulative_scale` are required and parsed but enter no quotient.

`--max-ledger-closure <x>` gates the largest closure: above the limit the
exit status is 1 and the report, with status `FAIL` and error class
`nonphysical`, still holds every measured value. Without the option nothing
is gated and the report says `not_applied`.

The mode adds to the report: `ledger_revision`, `sector`
(`run_sector_cells`, `cells`), `intervals_replayed`, `closures_evaluated`,
`arrays_summed`, `bytes_summed`, `ledger_closure` (`gate`, `limit`),
`max_closure` (`value`, `ledger`, `region`, `quantity`, `cut`,
`signed_residual`, `scale`), `max_inventory_disagreement` (`value`, `ledger`,
`region`, `quantity`, `cut`, `term`, `array_cut`, `booked`, `summed`,
`scale`), `closures` (one entry per ledger, region and quantity: `array`,
`blocks`, `intervals`, `max_closure`, `cut`, `max_inventory_disagreement`,
`inventory_cut`), `rows` (`total`, `replayed`, `sector`) and
`rows_not_replayed` (`heating`, `magnetic_flux_imbalance`). `cut` of a
closure is the later cut of its interval.

Memory: the series is opened with the reader's cache switched off and one
array is decoded, summed and released at a time, so the footprint does not
grow with the number of cuts.

## Build and test

The archive is built by the library's makefile, with the rest of the
library, and its tests are the group `archive` of the library's test table,
run by the runner of the AMPS test application (library MANUAL §2 and §7.10).
Its programs and libraries are in `<build>/archive/`. Until the retirement of
CMake (library DECISIONS items 59 and 60) the archive also had a stand-alone
CMake project; it can be read in commit `a048540`.

```sh
# from the AMPS root; <build> and <build-san> are absolute paths outside the library
c++ -std=c++17 -O2 -o <runner> test/srcAxisymmetricMHD/main.cpp

# Release, strict flags (-O3 -Wall -Wextra -Werror -pedantic -fno-fast-math -ffp-contract=off)
make -f src/models/axisymmetric_mhd/makefile AMHD_BUILD=<build> -j 4
<runner> --build <build> --group archive --output-on-failure

# Debug with address and undefined-behaviour sanitizers
make -f src/models/axisymmetric_mhd/makefile AMHD_BUILD=<build-san> AMHD_BUILD_TYPE=Debug AMHD_SANITIZE=1 -j 4
<runner> --build <build-san> --group archive --output-on-failure
```

Every test program prints one line per check (`PASS|FAIL <name> | measured: ...
| expected: ...`) and a final `SUMMARY <program>: PASS=<n> FAIL=<m>`; the exit
status is 0 only if no check failed. Test archives are a few kilobytes each,
are written below `<build>/scratch/<test>` (the `--scratch` argument) and are
removed at the end of the test.

| Test | Program | What it shows |
|---|---|---|
| `archive.sha256` | `amhd-test-archive-sha256` | FIPS 180-4 vectors (empty, `abc`, 448-bit, 896-bit, one million `a`), padding boundaries against coreutils digests, streaming splits |
| `archive.codec` | `amhd-test-archive-codec` | every codec rule accepted and refused: numbers, tokens, metadata, tables, index rows, paths, overflow, encoders, root, cuts, lineage, normative records, content, grid |
| `archive.roundtrip` | `amhd-test-archive-roundtrip` | layout, exact bytes, all arrays bit for bit, digests against the independent forger, geometry against long-double closed forms, zero flux imbalance and a negative control, bounded per-reader cache, concurrent reads, determinism, second schema |
| `archive.negative` | `amhd-test-archive-negative` | the reader refuses, with the right class: single-byte flips in every file, tampered rows, deleted and added files, duplicated and unsorted rows, hostile paths, symbolic links, wrong digest, schema versions, malformed metadata, overflow, truncated and over-long files, lineage, substitution, unsealed directories |
| `archive.coverage` | `amhd-test-archive-coverage` | half-open windows, final-state equality, interior gap, capability, array and scope gaps, cut removed after open |
| `archive.transaction` | `amhd-test-archive-transaction` | publish without replacement (existing archive byte-identical), failure before sealing leaves nothing, crash leftovers refused, both publish methods, writer validation |
| `archive.reader_only` | `amhd-test-archive-reader-only` | a program linked against the reader only reads an archive written by another process |
| `archive.inspect` | `amhd-test-archive-inspect` | exit statuses, identity mode, JSON report, flux gate, archive untouched, report never overwritten |
| `archive.replay_ledger` | `amhd-test-archive-replay-ledger` | `--replay-ledger`: a ledger that closes by construction (four cuts, one tag, both ledgers, a sector) closes at rounding level; with three arrays changed without the ledger every reported closure and inventory disagreement equals an extended-precision reference; the sum of an ill-conditioned array is exact; the closure gate; 28 defective tables or arrays refused with class and cut; optional blocks; 0/0 and x/0; a series of one cut; usage errors; archive untouched |
| `archive.reader_independence` | `tests/check_reader_independence.sh` | no writer symbol in codec, reader, `amhd-inspect`, reader-only program; no reader symbol in the writer; no file-modifying reference in codec and reader; controls |
| `archive.source_hygiene` | `tests/check_sources.sh` | no placeholder token, no trailing whitespace, UTF-8 |

Negative tests come in two forms. Raw damage is opened with the genuine
identity. A forged archive is made self-consistent by `tests/forge.hpp`
(rows re-hashed, digests re-chained, root and seal rewritten) and opened
twice: with the forged identity, where the violated rule itself must refuse
it, and with the genuine identity, where the answer must be
`generation_conflict`. Where a forgery is a valid archive of its own (for
example the last cut removed and everything re-sealed), only the out-of-band
identity can refuse it; the tests show exactly that.

Public headers are compiled in isolation by the target
`amhd_archive_header_check`.

## Use from other code

The library's makefile builds the targets `amhd_archive_codec`, `amhd_reader`,
`amhd_writer`, `amhd-inspect` and the test programs. A library goal builds
that library alone; a program that uses the archive links the static
libraries `<build>/archive/libamhd_reader.a` (or `libamhd_writer.a`) and
`<build>/archive/libamhd_archive_codec.a`, a library before the libraries it
uses (library MANUAL §5.4).

## Choices where the specification is silent

Each choice takes the stricter reading.

Format

1. Canonical floating numbers: only the `%.17g` rendering is accepted. A
   shorter spelling that would round-trip (`0.35`, `1.0`) is refused, so one
   value has one byte representation and identities are reproducible.
2. `series.txt` and `epoch.txt` have closed key sets: an unknown key is
   refused like a missing one. The key names, the enumeration tokens and the
   unit spellings (`kg.m/s`, `kg.m2/s`, `kg/m3`, `W/m3`, `T/m`, `1/s`, `1`)
   are chosen here; C1 and C2 list contents, not names.
3. `index.tsv` is outside the inventory (it cannot hold its own hash) and is
   bound by `index_digest` in the root. C1 names only root and seal as
   outside the inventory.
4. Text records have dtype `utf8`, shape `-`, unit `-`; the file suffix
   follows the kind.
5. Path components are limited to `[A-Za-z0-9._-]`; no empty directory and no
   unindexed directory may exist; the archive directory itself may not be a
   symbolic link.
6. The grid digest is the digest of the `grid/` index rows, by the rule C2
   gives for cuts. `grid/` holds the two coordinate records only; basis and
   dimensions are root keys.
7. A series starts at ordinal 0 with the zero predecessor. Continuation of a
   chain in a second archive (rollover) is not defined and not accepted.
8. Generation and accepted step count must increase strictly from cut to cut,
   like elapsed time; cumulative fallback and rejection counts must not
   decrease.
9. The record set is closed. `region`, `valid`, `flags` and `ledger.tsv` are
   required in every cut; the seven caches are optional per cut; a tag mass
   record is required for every tag name.
10. All `f64` elements must be finite. `min_rho_kg_m3` and `min_p_Pa` must be
    positive, `dt_s`, `cfl` and `max_div_b_residual` non-negative, `gamma`
    above 1, `mu0_H_m` positive.
11. `config.txt` must be strict `key=value` metadata with a `schema` key. Its
    other keys are not interpreted.
12. Limits applied before allocation: metadata 1 MiB, `index.tsv` 64 MiB, text
    records 256 MiB, values 16384 bytes, 64 list entries, rank 8, series
    dimensions up to 2^32-1, at most 9999999999 cuts.

Reader

13. A directory without `SEALED`, or whose name contains `.amhd-partial.`, is
    `invalid_input` (not an archive), not `corrupt`.
14. A wrong expected digest is `generation_conflict`; a malformed one is
    `invalid_input`; a directory that does not exist is `io_failure`.
15. An empty required schema is `unsupported`; the reader never opens
    "whatever is there".
16. `[t, t)` is refused except at the last time; a window ending exactly at an
    interior cut time includes that cut as its end bracket.
17. An array name that the schema does not define is `invalid_input` in
    `Window::Read` and `Cover`; a defined name absent from a cut is
    `missing_coverage`.
18. Flux sums that overflow binary64 are `nonphysical` instead of passing a
    limit as NaN.
19. The reader is safe for concurrent use of one object through the mutex of
    its cache; this is stated, tested for correct results, and not proven
    race-free (see below).
20. `Open` reads and verifies every `epoch.txt` and the whole predecessor
    chain at once, so a broken lineage anywhere refuses the archive, not just
    a window. C3 asks to load "only the bracketing cuts and validated
    metadata on demand": the array payloads, ledgers and track tables are
    loaded on demand; the cut metadata (a few hundred bytes per cut) is not.
    The cost of `Open` grows with the number of cuts.
21. `max_div_b_residual` of `epoch.txt` is taken as the producer's own
    dimensionless number. It is range-checked and reported next to the
    imbalance the reader recomputes from the stored fluxes; the two are not
    compared, because the specification does not define the stored quantity.

Writer

22. A target that exists (file, directory, empty directory, symbolic link) is
    `invalid_input`; nothing is replaced under any option.
23. Any failed call, including a refused stale or rejected cut, withdraws the
    whole series. A producer that wants to survive a refused cut must
    validate before calling.
24. Directories left by a crashed process are never adopted and never removed
    by a later writer; removing them is the operator's decision.
25. The writer uses one process and one thread per object.

Inspection tool

26. `--verify-all` requires `--expected-digest`. This deviates from the E2
    example line, which shows no digest: verification without an out-of-band
    identity cannot detect a truncated and re-sealed archive.
27. `--print-identity` verifies the whole archive before printing.
28. `--max-flux-imbalance` is optional; without it the report says the gate
    was `not_applied` and lists it under `not_evaluated`. The limit is a
    number of the problem (section 11 of the proposal), not of the format.
29. The report must lie outside the archive and must not exist.
30. `--replay-ledger` requires `--expected-digest`, like `--verify-all`, and
    each gate option belongs to its mode: `--max-flux-imbalance` with
    `--replay-ledger`, or `--max-ledger-closure` with `--verify-all`, is a
    usage error.
31. Error classes of the replay. Another header or revision token is
    `unsupported`. A token outside the closed sets of the revision, a
    missing or duplicated row, a number that is not canonical, a transfer in
    cut 0 and sector rows without a usable `run_sector_cells` are `corrupt`.
    A row whose `t_start_s` or `t_finish_s` is not the time of its cuts is
    `generation_conflict` (the table belongs to another interval). A sum
    that overflows binary64 is `nonphysical`.
32. `run_sector_cells` is required only when a table has sector rows;
    without them an absent or unusable key is not an error. The pair raw
    ledger and sector is refused for every row, the counted ones included.
    The counted rows (`heating`, `magnetic_flux_imbalance`) may be absent;
    when present their ledger, region, term, times and value are checked.
33. A failed closure gate is exit status 1 with error class `nonphysical`,
    as for the flux gate; unlike there, the report keeps the measured
    values, because the replay had finished when the gate was applied.
34. With `--max-ledger-closure` on a series of one cut there is no interval
    and nothing to gate: the answer is `missing_coverage` (exit status 1),
    not a pass. Without the option such a series passes with
    `intervals_replayed` 0 and `max_closure.value` null.
35. The booked `start` and `finish` are compared with the sums and reported
    (`max_inventory_disagreement`) but not gated; no limit for them is
    defined. `residual` and the two cumulative terms are not compared with
    anything.
36. Ties of a maximum are resolved by the first occurrence in the order cut,
    ledger (effective, raw), region (domain, sector), quantity.

## Deferred (not implemented, not stubbed)

* C4 field sampler and the C3 calls `query`, `gradients`, `surface`,
  `intersections`, `material_path`.
* Content rules of `tracks/surfaces.tsv` and `tracks/limits.tsv`: the tables
  are stored, hashed and checked as tables only.
* Column schema of `ledger.tsv` in reader and writer: checked as a table
  only. Revision `amhd-ledger-1` is interpreted by `amhd-inspect
  --replay-ledger` alone; its counted rows (`heating`,
  `magnetic_flux_imbalance`) and the terms `residual`, `cumulative_residual`
  and `cumulative_scale` are not compared with anything.
* Cross-checks of the derived caches against the conserved arrays and
  discrete operators.
* Lever arms in the recomputed geometry (volumes and areas only).
* Any MPI behaviour, including agreement of ranks on digests.
* Consumer-specific supplemental description (C2 last paragraph).
* Content rules of the restart payload (C5); only the container is provided.
* Rollover of a series across archives.
* Conversions other than `fixed-inertial-1`; such a token is `unsupported`.

## Not tested

* Durability: that `fsync` makes data survive power loss, and the state after
  power loss during the rename. The tests show the sequence of operations and
  the outcome of a killed process, not the behaviour of the storage.
* A crash between writing `SEALED` and the rename: covered only by the rule
  that a directory with the in-progress infix is refused.
* The automatic fallback from `renameat2` on a kernel or file system without
  it: the fallback path is tested by forcing it, the automatic selection only
  where `renameat2` exists.
* Data races: no thread-sanitizer run (its runtime is not installed on the
  development host). Concurrent reads are tested for correct results only.
* Big-endian hosts (the encoders move bytes explicitly, but were only ever
  run on a little-endian host). A host that does not store IEEE-754 binary64
  is refused at run time; that refusal was not exercised either.
* Arrays larger than a few hundred bytes; the size and overflow rules are
  tested on declared sizes, not by reading large files.
* The ledger replay on a ledger written by the solver. Every ledger of
  `archive.replay_ledger` is built by the test so that it closes; the test
  shows that the tool evaluates the stated quotients, not that any solver
  conserves anything. Its arrays have 12 cells; the replay of an archive of
  production size is not a registered test.
* File systems other than the one of the build tree; network file systems.
* Hard links and mount points inside an archive: they look like regular files
  and directories and are not detected. Their content is still hash-checked.
* The sanitizer build in sub-project mode (the sub-project mode was run in a
  Release build only).
