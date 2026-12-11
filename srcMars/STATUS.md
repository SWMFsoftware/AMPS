# Mars Corona Development Status

Last updated 2026-12-11 (America/Chicago)

## Hot C tables unpacked by the nightly entries (2026-12-11)

The 18 large Hot C tables in `data/input/Mars/MGITM_HotC/tables` (C–O,
C–CO₂, EID) are now stored as `*.tbl.gz`. The deck still reads the `.tbl`
names, and its SHA-256 values are those of the unpacked tables.

* **Table change.** The six Hot C entries (pdco, pdco2, pico, copdr,
  eidco2-permax-1561a/1657a) unpack every `tables/*.tbl.gz` beside its
  `.gz` before `Config.pl`, and keep the `.gz`.
  * A table is written only when it is missing or older than its `.gz`.
  * It is written to a temporary file and renamed into place, so concurrent
    entries never read a partial table.
  * A failed unpack stops the compile step.
* **Verified.**
  * The generated recipe was run twice under `make` on a scratch copy of
    the tables. The first run unpacked 18 tables with no temporary files
    left; the second rewrote nothing.
  * All 36 tables named in `mars-hot-carbon.in` match their SHA-256.
  * `amps-nightly check-table`: 204 blocks, 0 problems.
* **Docs.** `README.md`, `test/README.md` and `test/hot_carbon/README.md`
  give `gunzip -k data/input/Mars/MGITM_HotC/tables/*.tbl.gz` for runs
  outside the nightly.

## Faster source initialization: A1–A4 implemented (2026-12-11)

Plan: `doc/initialization-acceleration-plan.md`. Report and all runs:
`test_output/srcMars/init-acceleration-20261211/REPORT.md`. Uncommitted, on
top of 919e846.

* **Changed.**
  * A1: new `AtmospherePoint.h`. Rates in `C/Carbon.cpp`,
    `C/Recombination.cpp`, `O/Oxygen.cpp` and `BackgroundAtmosphere.cpp`
    take a point.
  * A2: `MTGCM.h` (`Locate`, `Interpolate(Location)`, exact lower-node fast
    path).
  * A3: new `SourceBalance.cpp`, plus `Mars.cpp` (`IntegrateCellSource`),
    `SourceCache.cpp`, `main.cpp`, `makefile`, `Mars.h`.
  * A4: `startup_maps = first-layer` in `Runtime.cpp` and `C/Carbon.cpp`,
    used by `MakefileTest/Table` and `test/run_merged_regression.py`.
  * New key `source_balance = cyclic | off` (optional).
  * READMEs updated.
* **New tests.**
  * `test/check_interpolation_equivalence.cpp`: V1, against the verbatim
    919e846 `Interpolate`.
  * `test/compare_source_payloads.py`: V2/V5, per-cell rows from two
    source caches.
* **Builds.** New C `059d879e…`, new O `ca6ca775…`; old (919e846) C
  `d85edf3c…`, O `9cc1ef56…`.
* **Verification, all PASS.**
  * **V1:** 6 Hot C atmospheres + PERMAX2 × 2 radii, 8.5·10⁹ comparisons,
    0 differences.
  * **V2:** every cell bitwise equal to the old build: the six C/O cases at
    np4, COpDR at np8.
  * **V3:** frozen-reference replays: the six cases at np4; EID1561 and
    Hot O at np8.
  * **V5:** `source_balance = off`; np1, np2 and np8 against old np4.
  * **V6:** the first-layer map is byte-equal to the old map's first 90,002
    lines.
* **Speed, paired old/new runs on disjoint cores, whole run.**
  * COpDR np8: −34 % (2244 s → 1481 s).
  * PDCO₂: −33 %.
  * EID1561 / EID1657: −21 % / −22 %.
  * Hot O: −17 %.
  * PDCO: −3 %; PICO: −4 %.
  * One repetition each, under other load.
* **Limitation.** The photon cases are limited by the above-grid `exp`
  extrapolation in the bounds scan, which A2 cannot shortcut exactly.
  Further gains need Track B (B1/B2), which changes results and needs
  approval. B3 (interpolation weights) remains a science decision.
* **Nightly Mars entries:** all Hot O and Hot C entries pass with the new
  build (COpDR: input check). Mars-ions was not run; it builds
  `srcMars-ions`, which uses none of the changed files.
* **Commands:** see REPORT.md.

## Hot C model library; staging removed (2026-12-11)

The Hot C build no longer needs `stage_handoff.py`. All five reactions are
compiled into every C build. The `.in` selects the reaction model, its
spectrum table and the C–O and C–CO₂ tables for each case. A table is a file
with a required SHA-256, or its values are written in the `table` block.

* **Removed.**
  * `C/stage_handoff.py`, `C/native_tables.json`, `C/EID1561.cpp`,
    `C/EID1657.cpp`;
  * the git-ignored `C/data/`;
  * the `Carbon::Case` enum and the `CarbonCases` table;
  * the six `stage_handoff` lines of `MakefileTest/Table`.
* **New.**
  * `C/Tables.{h,cpp}`;
  * `C/PhotonSpectrum.h`, `C/EIDSpectrum.h`, `C/CollisionCO.h`,
    `C/CollisionCCO2.h` (handoff code, D1);
  * `C/tools/import_hotc_handoff.py`;
  * `test/hot_carbon/check_tables.py` with `table_bitwise.cpp`, and
    `test/hot_carbon/check_library_inputs.py`;
  * `srcMars/README.md`: code description and an extension manual.
* **Changed.**
  * `C/Carbon.{h,cpp}`, `Runtime.{h,cpp}`, `Mars.h`, `main.cpp`, `makefile`;
  * `input/test/mars-hot-carbon.in`;
  * `test/README.md`, `test/hot_carbon/README.md`;
  * proposal §8.2.
* **Data.** 36 tables in `data/input/Mars/MGITM_HotC/tables/` (82 MB,
  restricted, untracked):
  * 18 photon spectra;
  * 16 EID spectra, 4 seasons × 4 emissions;
  * the two collision sets.

  The nightly host needs this directory.
* **Behavior change.** The per-case subsolar-latitude guard is removed; the
  latitude now comes only from the selected environment. The radius check
  remains. The code does not check that a table's season matches the
  atmosphere (README §8.2).

Verification (`test_output/srcMars/hotc-model-library-20261211/`, final
builds `C-build3` and `O-build`):

* **T1:** all 36 runtime tables bitwise equal to the arrays compiled from
  the original handoff headers, plus the three legacy photon totals. PASS.

  ```
  python3 -B srcMars/test/hot_carbon/check_tables.py HotC_handoff data/input/Mars/MGITM_HotC/tables OUT
  ```
* **T3:** `check_library_inputs.py C-build3/amps OUT`: 26/26 PASS, of
  which:
  * 6 reference cases;
  * 4 selections without a reference: PDCO with the PERMAX spectrum, EID
    APHMIN 1279 Å, an inline spectrum, and an absent unused table;
  * 16 rejections with located messages.
* **Replays** with `run_merged_regression.py`, all with empty DiffNum
  against the unchanged frozen references:
  * PDCO, PDCO₂, PICO and EIDCO₂ 1657 Å at 4 ranks;
  * EIDCO₂ 1561 Å at 4 and 8 ranks;
  * Hot O at 4 and 8 ranks.

  The C replays were also run with the first library build.
* `amps_nightly check-table`: 198 blocks, 0 problems.
* **Failures preserved.**
  * The first T1 run failed on 1657 Å because of a test defect: the
    handoff's generic `freq_data.h` (equal to the PERMAX 1561 Å header) was
    found first by the quoted include.
  * The first T3 run rejected a file of the wrong kind with a misleading
    message. The expectation was kept and the reader was fixed to check the
    kind first.
* The campaign's `REPORT.md` has the details.

Profiling report for the same day:
`test_output/srcMars/hot-oc-runtime-profile-20261211/REPORT.md`.

* Source initialization dominates every C case. Cells that reach Gauss
  order 32–64 (about 0.8 % of cells) take about 70 % of its time.
* COpDR spends about 33 % of its samples in `acos`/`asin` from repeated
  coordinate conversion.
* Ranked candidates:
  1. share the coordinate conversion (byte-identical);
  2. write a smaller PDCO₂ map;
  3. cost-balanced source integration;
  4. cap the Carbon order, which needs re-freeze approval.

## Hot C references moved to output/test_Mars-HotC (2026-12-11)

The frozen Hot C products moved from `srcMars/test/hot_carbon/references/`
to `output/test_Mars-HotC/<case>/`, beside `test_Mars-HotO`. `output` links
to the data checkout's `data/output`, so the files are now in
`SWMF_data/PT/AMPS/data/output/test_Mars-HotC/`, untracked. All 22 files
were copied with `cp -a`; the SHA-256 lists before and after are identical,
and the old directory was then removed. The six Table entries' 15
`DiffNum.pl` paths, `run_merged_regression.py`, `hot_carbon/run_regression.py`
and `hot_carbon/README.md` use the new location. The earlier entries below
keep the old path as history.

* `amps_nightly check-table`: 198 blocks, 0 problems. Every reference path
  the Table names exists.
* The Table's three PDCO `DiffNum.pl` comparisons, run on the np4 PDCO
  replay in `test_output/srcMars/rate-coefficient-library-20261211/runs/C-pdco-mdp`:
  empty diff. A perturbed production value gives a non-empty diff.
* `run_merged_regression.py pdco ... runs/C-pdco-refmove --ranks 4`: PASS,
  empty DiffNum.
* COpDR still has no frozen particle reference; its entry is an input check.
* All Mars Hot O and Hot C entries then passed on the current working tree
  (C build `C-build-mdp`, `-model-data-path=.../MGITM_HotC`; O build
  `O-build-final`), each with empty DiffNum against its frozen reference:
  Hot O np4 and np8; PDCO, PDCO₂, PICO and EIDCO₂ 1657 Å np4; EIDCO₂ 1561 Å
  np4 and np8 (`runs/C-<case>-now*`, `runs/C-pdco-refmove`, `runs/O-final`).
  COpDR passed its input check. The first np8 1561 Å attempt reused the
  np4 directory and stopped with FileExistsError before AMPS started; the
  rerun in its own directory passed. Mars-ions builds `srcMars-ions` and
  was not run.

## Recombination rate library and model-data-path atmospheres (2026-12-11)

`rate_model` now selects the O₂⁺ and CO⁺ recombination coefficient at run
time from a compiled library (Mehr, Hodges, Peverall; Rosen, Cloutier,
Mitchell) or from a user `rate_coefficient` block: a piecewise
a·(Tref/Te)^b·exp(−c/Te) in cm³/s
([doc](doc/recombination-rate-coefficients.md)). The `DRO2p`/`DRCOp`
macros are gone. The m⁻³→cm⁻³ density conversion is applied once for
every law. The former Hodges and Peverall branches omitted it, which made
them 10¹² too large; that form dated from the cm⁻³ MTGCM files.

Carbon atmospheres now resolve against `PIC::UserModelInputDataPath`
(`data_root = model-data-path`). The six Hot C Table entries pass
`-model-data-path=${PTDIR}/data/input/Mars/MGITM_HotC`.
`stage_handoff.py` no longer links atmospheres under `srcMars`.

**Incident.** Two concurrent isolated builds rewrote the four atmosphere
symlinks' targets in `HotC_handoff/New_MGITM_HotC` at 11:27, through
`ampsConfigLib::RecursiveSubstitute`. That zero-filled parts of AEQMIN,
AEQMAX and PERMAX. All three were restored from `HotC_handoff.tar` and
match their declared SHA-256. PERMIN lost only its mtime. The links that
allowed this are now removed.

Evidence is in `test_output/srcMars/rate-coefficient-library-20261211/`.

* Stand-alone: `python3 -B srcMars/test/rate_coefficients/check_rate_coefficients.py OUTDIR`
  PASS. 640,256 evaluations of library Mehr/Rosen are bitwise equal to
  the removed expressions. All laws match an independent evaluation to
  1e-14, and 12 parser rejections pass.
* O replay, library Mehr: PASS at np4 and np8, plus np4 on the final
  build. The DiffNum output is empty.
* O replay, user block restating Mehr: PASS. `test_Mars.dat` is
  byte-identical to the library run.
* PDCO np4 from `MGITM_HotC` via `-model-data-path`: PASS. The DiffNum
  output is empty.
* Hot-O totals on PERMAX2 (s⁻¹): Mehr 3.388452e28, Hodges 2.652321e28,
  Peverall 4.166782e28.
* `--check-input`: all six C cases and O pass. Seven invalid inputs fail
  before the mesh is built.
* `amps_nightly check-table`: 198 blocks, 0 problems.
* COpDR, one step, np4, Rosen: the new build and the `5d69b11` build give
  the same total hot-C source, 1.604617e24 s⁻¹, and byte-identical
  `test_Mars.dat` and output files. Each took 70.6 min, almost all of it
  source initialization.
* Open: library coefficients are not yet checked
  against the cited papers. The stale-default model data path error is
  untested. `MGITM_HotC` is untracked in SWMF_data, so the nightly needs
  it committed there or copied to passion. The Oxygen deck still uses
  `data_root = checkout`.

## Source lookup and repeat-run cache (2026-12-11)

Photon source and background extrema now share the parent density at
each scan point. The photon rate bypasses interpolation in shadow, and
M-GITM reads all of a rank's fields in one pass. The one-rank PDCO
loader benchmark fell from 15.86 to 0.67 median CPU seconds. The
optional `--source-cache` restores initialized rates and bounds from
verified rank-local entries. Warm PDCO reached its first iteration in
33.1 s and finished the 100-step comparison in 68.2 s. Hot O and the
cold, warm and damaged-cache PDCO runs matched their frozen references.
The damaged entry was rebuilt byte for byte. See the [benchmark and
test receipts](../test_output/srcMars/pdco-source-reuse/REPORT.md).

## Runtime reaction selection proposal (2026-12-11)

At the user's direction, the build deck will hold only the species lists,
build modes and callback wiring; debugger and load-balancing modes stay
there. Everything initialized at run start moves to the runtime `.in`:
body radius, atmosphere model, reactions, rate laws, tables, collisions
and case numerics. All reaction implementations are compiled and selected
by name. Tables become hash-checked runtime files, which removes the
handoff staging step from the build. The
[proposal](doc/runtime-reaction-selection-proposal.md) lists the current
build-time switches, the input schema, the gates and five open decisions.
No code was changed.

Revised the same day with the user's answers. The handoff
implementations may be committed (D1). Reaction data follow the I3
pattern: `.in` values or a user file (D2). Relative file names resolve
against `Config.pl -model-data-path`; the tests use
`data/input/Mars/MGITM_HotC` (D3). Its four C atmospheres hash equal
to the staged copies. Every deck takes the O deck's execution-time load
balancing (D4); test builds still force particle-number balancing
(`src/pic/picGlobal.dfn:559-570`), so no reference is affected. D5
stays open; proposal §8.1 lists the unused O₂⁺ and CO⁺ coefficient sets,
the 10¹² unit defect of Hodges and Peverall, and an electron-temperature
profile in `C/Recombination.cpp` that is computed but not used.
`MGITM_HotC` is untracked in the SWMF_data checkout. No code was changed.

## PDCO startup profile (2026-12-11)

The four-rank PDCO baseline spent 306.4 s between cell-volume setup
and time-step setup. M-GITM interpolation appeared in 35 of 36
rank-zero samples from that interval. Sharing the spherical
coordinates across neutral density fields and caching top-layer
extrapolation coefficients reduced the interval to 213.1 s (30.5%).
The full 100-step run fell from 395.0 s to 279.2 s and passed the
frozen PDCO comparison with byte-identical particle statistics and
photon profile. The reader comparison matched 2,479,518 probes
bitwise across the five native atmospheres. The [profile report](../test_output/srcMars/pdco-startup-profile/REPORT.md)
has the timing markers, stacks and regression receipts.

## Hot C Table entry style (2026-12-11)

At the user's request the six `Mars-HotC-<case>` Table entries now follow
their `Mars-Hot-Oxygen` neighbor. Each check stage calls `DiffNum.pl`
directly and writes one `.diff` file. It compares the statistics, the
`run.log` injection rate and the source profile with frozen references.
The Python checker, the trailing `test ! -s` lines and the PDCO₂
`data_root` rewrite were removed. Python remains only for the
`stage_handoff.py` step, which hash-checks the restricted handoff inputs
and adapts their C++ source.

The new `references/<case>/production.ref_np<N>` files copy the frozen
`reference.json` rates. No tolerance or existing reference changed. The
checks ran on copies of the passing merged replays: 6 PASS, including
EIDCO₂ 1561 Å at eight ranks. Each of 10 deliberate defects produced a
non-empty diff. COpDR's input-only check passed and failed as expected.
The nightly Table lint reports 0 problems. No new 100-step simulation was
run. Evidence is in `test_output/srcMars/hot-carbon-table-style-20261211/`.

## Shared Mars replay implementation (2026-12-10)

The shared `srcMars` entry point resolves O and C case catalogs and a named
environment. The O-only compatibility build replays PERMAX2 at 3,396 km.
One C-only executable at 3,388.25 km accepts all six Carbon cases. Its
restricted tables come from the hash-checked handoff provisioning step.
The driver records source-envelope violations during the legacy sampling
procedure. Physical O+C qualification still needs the approved common
environment, conservative source envelopes and a valid collision majorant.

The GNU 9.4.0 / Open MPI campaign passed all eight frozen 100-step
comparisons with empty DiffNum output. Hot O and EIDCO₂ 1561 Å passed
on four and eight ranks. PDCO, PDCO₂, PICO and EIDCO₂ 1657 Å passed on
four ranks. COpDR passed runtime input selection and has no frozen
100-step reference. Builds and replays shared an eight-physical-core
affinity limit. The O+C executable compiled and resolved a C-only PDCO
input at 3,388.25 km. The [campaign report](../test_output/srcMars/merged-corona/REPORT.md)
contains comparison receipts, build identity, and remaining joint-run
qualification gates. The [test README](test/README.md) gives the commands.

The launch decks now pair `.conf` with one `.in` per species under
`input/test/`. Pass `-case NAME` to select a reaction and its named
environment from that species deck. The three builds and all seven
case selections passed linked input checks. The selected physical
settings and dataset hashes matched the earlier replay inputs for
every case, including the PDCO₂ diagnostic. The configuration checks
are under `test_output/srcMars/mars-case-cli/`.

## Hot C integration baseline (2026-12-10)

The pre-merge regression suite covers PDCO, PDCO₂, PICO, COpDR and separate
PERMAX EIDCO₂ 1561 and 1657 Å cases. The Hot C decks use the selected Mars
radius of 3,388.25 km. PDCO₂ reads AEQMAX for production and collisions and
PERMAX2 for its startup diagnostic. Each case has a Table entry in the
`planets` family. The case inputs, checks and commands are in
[the Hot C regression README](test/hot_carbon/README.md).

Reference calculations on passion are limited to 50% of the machine across
all concurrent work. This host has 18 physical cores. The campaign uses eight
physical cores for builds and runs, with one reference simulation at a time.

## Objective

Develop and validate the AMPS Mars hot-oxygen corona application in `srcMars/`.
The current work package restores the `Mars-Hot-Oxygen` nightly regression
against the current `srcMars`, with 100 configured iterations and new GNU/Open
MPI references on four and eight ranks. The user approved initial enablement
on passion. This file is the persistent handoff and development log; historical
2026-11-03 build-only statements below describe that earlier work package.

## Latest Work Package: Table Convention Correction (2026-11-22)

- Source baseline: `c42b555c1a42dc938311bb0175384f158dca5201` plus the
  current working-tree changes. The user selected current `srcMars`, 100
  nightly iterations, GNU/Open MPI and initial enablement on passion.
- At the user's request, the test now follows its neighboring Table entries:
  shared `DiffNum.pl` directly, the existing MPI-rank reference naming, and
  the default run-directory/run targets. No Python helper is part of this test.
- `Keys` names `${PTDIR}/data/input/Mars/MTGCM_equinox_SL` exactly. The reader
  appends only `MGITM_PERMAX2.dat`; the compile rule uses `gunzip -kf` beside
  the original gzip, retaining that archive. The previous InputData staging
  path, custom checker/manifests and added Python helper/test files were removed.
- The production nightly loop still reads the configured 100-step limit and
  logs its completion; the separate completion JSON protocol was removed.
  The background-species index repair remains necessary for oxygen-only runs.
- The installed `[3]` four-rank and eight-rank references remain the independently
  repeated 100-step baselines. Their initial generation evidence is preserved
  under `test_output/srcMars/hot-oxygen-20261122T194753Z/`, including the two
  original background-index ERROR attempts. That campaign documents the prior
  helper-based workflow, not the current Table implementation.
- Verification of the simplified entry completed in
  `test_output/srcMars/hot-oxygen-table-20261122T201913Z/`: clean GNU 9.4.0 /
  Open MPI 4.0.3 build PASS; 6 existing Table tests PASS; fresh 4- and 8-rank
  production runs each completed 100 iterations and passed the direct
  `DiffNum.pl` check, with empty `.diff` files and byte-identical reference
  matches. Current checks: 8 PASS, 0 FAIL, 0 ERROR, 0 SKIPPED. No reference
  refresh or threshold change was needed. The gzip hash remained unchanged.
  Commands, build identity, data hashes and evidence are in that campaign's
  `REPORT.md`; the current entry is documented in `srcMars/test/README.md`.
- Existing negative-scale-height warnings are retained. Numerical regression
  agreement does not establish observational validation. No lunar test IDs or
  roadmap files were changed; the pre-existing root Makefile edit is preserved.

## Working Constraints

- All reads, writes, builds, tests, and generated artifacts must remain inside
  the current AMPS repository (`/data/vtenishe/Mars-test/AMPS`) or its
  subdirectories.
- Preserve unrelated and pre-existing user changes.
- Update this file after each material code, configuration, build, test, or
  design change.
- Record exact verification commands and outcomes, including failures and known
  limitations.

## Repository Baseline

- Branch: `master`
- Starting commit observed: `2369abe`
- Baseline inspection date: 2026-11-03
- Build state at baseline: not tested before repair work.

The following changes already existed when tracking began and are treated as
user-owned/inherited work.

### Modified tracked files

- `srcMars/BackgroundAtmosphere.cpp`
- `srcMars/DifferentialCrossSection.h`
- `srcMars/MTGCM.h`
- `srcMars/Mars.cpp`
- `srcMars/Mars.dfn`
- `srcMars/Mars.h`
- `srcMars/MarsBackgroundAtmosphereFox.h`
- `srcMars/m-gitm.h`
- `srcMars/main.cpp`
- `srcMars/main_lib.cpp`

At baseline these tracked changes totaled approximately 540 insertions and 504
deletions. They have not been comprehensively reviewed; this session addressed
only the blockers encountered while compiling the current oxygen-only case.

### Untracked files and directories

- `srcMars/DifferentialCrossSection_O-CO2-Edependent.h`
- `srcMars/DifferentialCrossSection_O-CO2.h`
- `srcMars/DifferentialCrossSection_O-CO2_singleCollE_2_5eV.h`
- `srcMars/NewOCO2-2.5eV-v03.h`
- `srcMars/NewOCO2-allE-total-smoothed.h`
- `srcMars/NewOCO2-table_E.h`
- `srcMars/newestsources/` (alternate source tree containing Mars application
  sources and a makefile)

## Current State

- Workspace scope and status-tracking requirements are established.
- Existing `srcMars` modifications were inventoried before build repairs began.
- The configured application is oxygen-only (`SpeciesList=O`; generated
  `_O_SPEC_=0`).
- A clean `make -j` completes and produces the root-level `amps` executable.
- The generated executable is a dynamically linked, non-stripped, 64-bit x86-64
  ELF file. At the final check it was 2,258,968 bytes.
- The 26 M-GITM path-construction `-Wformat-overflow` warnings and both obsolete
  configuration warnings have been removed.
- No simulation/runtime validation has been performed yet.

## Build Procedure

From the repository root:

```bash
rm -rf /data/vtenishe/Mars-test/AMPS/build
make -j
```

The clean removal is required before compilation so that AMPS regenerates the
working source tree from the current configuration and `srcMars` sources.

## Changes Made During Build Repair

### `mars.pl`

- Added the current repository directory to Perl's module search path using
  `Cwd` and `use lib cwd`.
- This allows plain `make -j` to locate the local `ampsConfigLib.pm`; an external
  `PERL5LIB=.` environment override is no longer required.
- The root-level `mars.pl` was already present but is currently untracked by Git.

### `srcMars/Mars.cpp`

- Updated volume-injection associated-data access from the obsolete
  `PIC::Mesh::cDataCenterNode::LocalParticleVolumeInjectionRateOffset` owner to
  `PIC::Mesh::cDataCenterNode_static_data::LocalParticleVolumeInjectionRateOffset`.
- Compiled hot-carbon integration cases only when `_C_SPEC_ >= 0`.
- Compiled the legacy hot-carbon particle-production implementation only when
  carbon is configured; the oxygen-only build receives a zero-return stub.
- Restored pointer member access (`->`) for the current AMPS mesh API.

### `srcMars/main.cpp`

- Restored pointer member access (`PIC::Mesh::mesh->...`) throughout mesh setup,
  allocation, distribution, diagnostics, and sampling code. The current AMPS
  API declares `PIC::Mesh::mesh` as a pointer.

## Known Warnings and Limitations

- OpenMPI repeatedly prints `opal_ifinit: socket() failed with errno=1` in this
  restricted environment for compiler-wrapper invocations. Compilation and
  linking still complete with exit 0; this is environment noise rather than a
  Mars source warning.
- The build verifies compilation and linkage only; it does not establish that
  the model initializes successfully with its input datasets or produces
  physically valid hot-oxygen corona results.

## Warning Remediation

The warning fix was implemented and verified on 2026-11-03:

1. Added `newMars::GetMGITMInputFilePath()` in `Mars.h`. It constructs the full
   filename as a `std::string` once per loading routine.
2. Replaced all 26 active fixed-buffer `sprintf` calls with reuse of that path:
   5 sites in `BackgroundAtmosphere.cpp`, 12 in `Mars.h`, and 9 in `main.cpp`.
3. Hardened both dataset readers (`MTGCM.h` and `m-gitm.h`) by rejecting null or
   overlong filenames before copying into their 2000-byte `DataFileName` arrays.
   Checked `strlen` plus `memcpy` avoids both overflow and silent truncation.
4. Removed deprecated `WorkingSourceDirectory=srcTemp` from `mars.input`.
5. Replaced the obsolete `#UserDefinitions` block with supported explicit
   definitions in `#General` and `#Mesh`. A generated-file comparison caught
   that simply removing the obsolete block changed PIC and mesh modes to off,
   despite the configurator's claim that the block had no effect. The final
   generated configuration again has PIC user definitions enabled and mesh user
   definitions on, matching the pre-fix behavior.

The required clean `make -j` completes without the former compiler or
configuration warnings. The OpenMPI socket diagnostic remains environment-only.

## Verification Log

| Date | Command/check | Result |
| --- | --- | --- |
| 2026-11-03 | `git status --short -- srcMars` | Confirmed inherited modified and untracked files listed above. |
| 2026-11-03 | `git diff --stat -- srcMars` | Confirmed 10 modified tracked files; no interpretation or validation performed. |
| 2026-11-03 | Remove `build/`; `make -j` | Failed during configuration because `mars.pl` could not locate local `ampsConfigLib.pm`. |
| 2026-11-03 | Remove `build/`; `PERL5LIB=. make -j` | Reached Mars compilation; exposed obsolete center-node offset ownership and unguarded hot-carbon references. |
| 2026-11-03 | Remove `build/`; `PERL5LIB=. make -j` after first repair | Reached `main.cpp`; exposed object-style access to pointer-valued `PIC::Mesh::mesh`. |
| 2026-11-03 | Remove `build/`; `PERL5LIB=. make -j` after mesh repair | Passed compilation and final link; exit 0. |
| 2026-11-03 | Remove `build/`; plain `make -j` after `mars.pl` repair | Passed clean configuration, compilation, and final link; exit 0. |
| 2026-11-03 | `file amps` and `stat` | Verified executable 64-bit x86-64 ELF, 2,258,744 bytes. |
| 2026-11-03 | Remove `build/`; `make -s -j` warning investigation | Passed configuration, compilation, and final link; exit 0. Found one repeated C++ warning class (26 unsafe path-formatting sites), two obsolete configuration constructs, and one restricted-environment OpenMPI diagnostic. |
| 2026-11-03 | Remove `build/`; `make -j` after initial warning fix | Passed with exit 0 and removed the compiler/configuration warnings. Generated-mode comparison found that direct removal of the obsolete block had disabled PIC and mesh user-definition modes. |
| 2026-11-03 | Remove `build/`; `make -j` after supported mode definitions | Passed configuration, compilation, and final link with exit 0. Former `-Wformat-overflow` and obsolete-configuration warnings were absent; PIC user definitions remained enabled and mesh user definitions remained on. The OpenMPI environment diagnostic remained. |
| 2026-11-03 | `file amps` and `stat` after warning fix | Verified executable 64-bit x86-64 ELF, 2,258,968 bytes. |

## Active Sources Versus `newestsources`

Comparison completed on 2026-11-03. `srcMars/newestsources/` is not the newest
tree despite its name. Of 15 common top-level source files, 8 are byte-identical
and 7 differ. The identical files are `DifferentialCrossSection.h`,
`EnergyGridFox.h`, `ForwardScatteringCrossSection.h`,
`Kharchenko-2000-fig-3.h`, `MarsBackgroundAtmosphereFox.cpp`,
`MarsBackgroundAtmosphereFox.h`, `main_lib.cpp`, and `makefile`.

Evidence and conclusions:

- Embedded revision identifiers place most of `newestsources` between 2011 and
  March 2016. Active `BackgroundAtmosphere.cpp`, `Mars.cpp`, `Mars.dfn`, `Mars.h`,
  and `main.cpp` identify September 2016 revisions. The active tree also contains
  O-CO2 differential-cross-section data labelled 2019 and 2021, plus the local
  2026 compatibility and safety fixes.
- `newestsources` uses the pre-pointer AMPS mesh API (`PIC::Mesh::mesh.member`),
  so it is not source-compatible with the current AMPS core without the same
  pointer/API migration already applied to the active tree.
- The two trees target different M-GITM schemas. `newestsources` reads
  `MGITM_AEQUMIN-SDC.dat` with columns 3-17, including O2, O+, and CO2+ slots.
  The active tree reads `MGITM_PERMAX2.dat` with columns 4-15 and a different
  altitude-token parse. These files must not be mixed without checking the data
  header and column definitions.
- The active tree has more collision physics for the present hot-O case: it adds
  an energy-dependent O-CO2 angular cross section and uses it for total cross
  section, maximum collision frequency, and scattering-angle sampling. The
  snapshot uses a constant `2.0e-18` O-CO2 cross section and applies the O
  scattering-angle model to non-O collisions.
- `newestsources` retains more source physics in two other areas. Its active hot-O
  production calculation extrapolates electron density above approximately
  235 km and constrains it relative to O2+. It also retains an active hot-carbon
  production model for COp dissociative recombination and CO photodissociation.
  The active tree uses direct M-GITM electron density in the production rate and
  comments out the old hot-carbon production-rate function; a carbon-enabled
  build would need repair.
- The active `OxigenTGCM()` independently calculates a related high-altitude
  electron extrapolation for an unconditional startup diagnostic and writes an
  approximately 834,624-row `interpolation.dat`, but that corrected density is
  not used by `ProductionRateCaluclation_HotO()`.
- Loss-model settings are scenario-specific rather than simply better or worse.
  The snapshot selects solar-minimum photoionization, a 300 km ionopause, and
  zero subsolar latitude. The active tree selects moderate photoionization, a
  350 km ionopause, and -24 degree subsolar latitude.
- The active O-CO2 implementation contains extensive unconditional diagnostic
  output and integration/interpolation code that has compiled but has not been
  exercised or scientifically validated in this workspace. Newer data alone is
  not evidence of a better physical result.
- No `MGITM_PERMAX2.dat` or `MGITM_AEQUMIN-SDC.dat` is present under the local
  `InputData/` tree, and the generated model-data path currently points outside
  this workspace. Therefore a controlled runtime comparison was not possible.

Recommendation: retain active `srcMars/` as the engineering baseline for the
hot-oxygen application because it is newer, compiles with current AMPS, has safer
I/O, and includes the newer O-CO2 collision data. Do not replace it wholesale
with `newestsources`. Treat the snapshot as a source of two candidate features
to review and port selectively: the high-altitude electron-density treatment and
the hot-carbon source model. Either port requires a defined M-GITM schema and
numerical/physical regression tests.

## Open Questions

- What concrete physical model, input data, defect, or simulation case should be
  addressed first?
- Is `srcMars/newestsources/` a reference snapshot, a migration target, or the
  intended active implementation?
- What runtime case and physical diagnostics define acceptance for the current
  hot-oxygen corona work?

## Development Log

### 2026-11-03

- Created this status file at the user's request.
- Established the repository boundary and captured the pre-existing `srcMars`
  working-tree state.
- Removed and regenerated `build/` for each full compilation attempt.
- Repaired Perl module discovery, two AMPS API compatibility issues, and
  oxygen-only conditional compilation.
- Completed a clean parallel build with the exact requested `make -j` command.
- Produced the root-level `amps` executable; did not launch a simulation.
- Repeated a clean quiet parallel build to classify warnings. Documented the
  exact warning sources and a prioritized repair proposal; no warning fixes were
  applied during this diagnostic pass.
- Implemented centralized safe M-GITM path construction and checked dataset
  filename storage, removing all 26 format-overflow warnings.
- Removed obsolete configuration constructs while preserving the previously
  generated PIC and mesh user-definition modes through supported definitions.
- Completed the required clean parallel build after the final fix; only the
  restricted-environment OpenMPI socket diagnostic remains.
- Compared all active Mars sources with `srcMars/newestsources/`; documented
  provenance, API and M-GITM schema differences, split physics capabilities,
  runtime-validation blockers, and the recommendation to retain the active tree
  while selectively reviewing the snapshot's high-altitude and hot-carbon code.

