# Nightly tests of the axisymmetric MHD library: a test application built the AMPS way

**Proposal for the owner's decision · Draft 2.0 · 27 December 2026**

**Status: written at the owner's request of 27 December 2026. Nothing in it is implemented and nothing in it is authorized. It changes no code, no gate, no row and no earlier document.**

- **Draft 2.0 follows the owner's direction of 27 December 2026:** no CMake; a separate application, configured with `./Config.pl` and compiled and linked with make, as the other AMPS tests are. Draft 1.0 proposed to call the CMake build from the nightly. Sections 2.1 and 3.1 are unchanged from it.
- "Stand-alone" means: the library's own tests. No particle code is used and the solver is linked to no AMPS model. Term 6 of DECISIONS item 20 (no AMPS linkage) is not touched.
- Run times are those CTest recorded in three earlier jobs on this machine (`passion`): `amhd-dev-move.5BQo7ujK`, `amhd-stage-a.3M5o3TCj` and the run of record `amhd-stage-b.kVHLOclh`. Every test is serial, so a time is both its wall time and its processor time.
- The AMPS build, the test applications under `test/` and the nightly routine in `utility/nightly/` were read on 27 December 2026.
- Names of new files, tests and checks are working names.

## 1. The short answer

- **CMake is not needed in principle.** It is the form the parent proposal asked for: a stand-alone build that leaves the AMPS build alone. Everything it does for the library can be done by make and a small runner (section 2.3).
- **Proposed: a test application, `test/srcAxisymmetricMHD`.** It is configured with `./Config.pl -application=test/axisymmetric-mhd` and built with `make`, like `test/srcCellMeasureTest` and the others. Its executable `amps` is the runner of the library's tests.
- **The tests themselves do not change.** The same test programs, rows, gates, expected inventories and receipts.
- **CMake goes only after the make build has reproduced the formal jobs row for row** (section 3.5).
- **Every night:** about 4 hours of processor time, about 2.2 hours on four cores, plus the compilation of the AMPS core that every application needs.
- **One precondition.** The nightly tests the `master` branch of the repository. The library is not committed, so nothing of it can run in the nightly until the owner commits and pushes it.
- **A departure to decide.** The parent proposal names CMake and CTest (its table of files in §3.2, and "Use standalone CTest for the controlled library" in its test chapter). Replacing them is the owner's decision NT-10.

## 2. What exists

### 2.1 The library's tests

| Group | What it checks | Tests | Time | Receipt today |
|---|---|---|---|---|
| `general` | Deck parser, face kernels and Riemann solvers against exact jump relations, the solver registry, constrained transport, flux correction, the placeholder scan | 14 | 6 s | PASS (38 rows) |
| `bounded` | The planar benchmark at small size, the uniform piston | 12 | 15 s | PASS (65 rows) |
| `archive` | Codec, round trip, transactions, altered and cut archives, the reader without the writer | 11 | 5 min | no receipt; counted checks |
| `run2d` | Decks, manifests, restart, the example decks | 5 | 1 min | no receipt; counted checks |
| `analysis` | Region map and cap metrics | 2 | under 1 s | no receipt; counted checks |
| `planar-release` | Shock tubes and pistons against the independent Lagrangian reference | 11 | 26 min | PASS WITH 2 ACCEPTED LIMITATIONS |
| `qualification` | The matrix of schemes (HLL and HLLD, first and second order, with and without the shock-layer correction) | 13 | 31 min | PASS |
| `reference` | The independent references' own tests: planar, cylindrical, radial, manufactured surfaces | 73 | 40 min | no receipt; counted checks |
| `meridian` | The two-dimensional solver: kernels, static balance, flux loop, magnetic ring against the cylindrical reference, torsional wave | 9 | 104 min | PASS WITH 6 ACCEPTED LIMITATIONS |
| `solar` | Stage B: quiet wind, pulses against the radial reference, tracker, shock-front switch, cap driver, cap campaign | 42 | 23 h | not qualified: 129 PASS, 5 FAIL of 134 |

- The longest tests: `meridian.torsional` 85 min; in `solar`, the cap campaign 13.8 h and four pulse tests of 45 min to 3.5 h.
- The wall-shock tests of item 44 are not in the 23 hours: 51 min and 5.3 h, 6 FAIL of 6.
- One formal stage B run leaves 141 GB of results.

### 2.2 How AMPS tests are built and run

- **A test application** is a directory under `test/` with `main.cpp`, `main_lib.cpp` and a `makefile` that has the targets `lib` and `amps`, and an input file under `input/test/` that names the directory. `./Config.pl -application=test/<name>` selects it, and `make` builds the executable `amps`.
- **The nightly routine** starts by cron at 20:00 on `passion`, clones `master`, and runs the runners of `utility/nightly/runners.json`, each in its own copy of the checkout with its own time limit.
- **Two ways into it exist.** A block of `MakefileTest/Table` (compile, run, check; PASS when the result file is empty). Or a command runner that first runs `Config.pl` and `make amps` and then starts the built program, which writes one result row per test into `results.jsonl`; four runners of the ECSIM field solver work this way.
- Long tests run in a second routine, `runners.long.json`, on Saturdays at 10:00 on `passion`.

### 2.3 What CMake and CTest do today, and what replaces each

| Today | With make |
|---|---|
| CMake compiles the libraries and about 90 programs: the tests, the references, `amhd-run`, `amhd-inspect`, `amhd-receipt` | One makefile in the library lists the sources, the fixed flags and the programs |
| CTest holds the list of about 190 tests with their groups and time limits (`cmake/AmhdTests.cmake` and seven more files) | One test table, a text file, read by the runner |
| CTest keeps the order: the start of a group first, its receipt last, declared predecessors before their dependants | The runner keeps the order from the table |
| CTest runs several tests at a time and stops one that exceeds its limit | The runner does the same |
| Three tests call CMake themselves to make a second build without the solar part | The makefile builds that variant into a second object directory |
| An option builds with the sanitizers | A make variable and a third object directory |
| A CMake script writes the header with the digest of the sources | A make rule |

**Already checked on 27 December 2026** (DECISIONS item 47): the 30 production sources, built with plain make and the AMPS compiler, give the same bytes of solver data as the CMake build on three example decks.

## 3. The proposed program

### 3.1 Tiers

| Tier | When | Content | Processor time | On four cores |
|---|---|---|---|---|
| T0 build | every night | The normal build, in which a compiler warning is an error; the build without the solar part; the build with the address and undefined-behaviour sanitizers, which then runs `general` and `bounded` | about 30 min | about 10 min |
| T1 quick | every night | `general`, `bounded`, `archive`, `run2d`, `analysis` | 6 min | 3 min |
| T2 verification | every night | `reference`, `planar-release`, `qualification` | 97 min | about 35 min |
| T3 two dimensions | every night | `meridian`, whole, with its receipt | 104 min | 85 min (the torsional wave) |
| T3b solar, short | every night, optional | The `solar` tests under 15 minutes each that do not need the campaign's output: about 36 of 42. No receipt of the group. | about 60 min | about 20 min |
| T4 solar, full | weekly, later | The whole `solar` group with its receipt | 23 h | about 14 h |

- T0 to T3 together: about 4 hours of processor time. On four cores about 2.2 hours with the groups one after another, as the formal scripts run them; the torsional wave alone is 85 minutes of it. Proposed time limit of the runner: 240 minutes.
- The groups run in the order of the formal scripts, because `qualification` reads the reference written by `planar-release` and the ring rows of `meridian` read the cylindrical ladder.
- A group is run whole. Leaving a test out would make its receipt fail on missing rows.
- **T4 is proposed for later.** Stage B is not qualified and its open questions are with the owner. Until they are decided, the weekly run would spend 14 hours to repeat a known result. T3b guards the stage B code in the meantime.

### 3.2 The application

**Files.**

| File | What it is |
|---|---|
| `input/test/axisymmetric-mhd.input` | The application's input file. It names the project directory and switches the optional particle models off. |
| `test/srcAxisymmetricMHD/makefile` | The targets `lib` and `amps` that AMPS expects. `lib` also calls the library's makefile. |
| `test/srcAxisymmetricMHD/main.cpp` | The runner. It becomes the executable `amps`. |
| `test/srcAxisymmetricMHD/main_lib.cpp` | The library part that every application has; empty here. |
| `src/models/axisymmetric_mhd/makefile` | Builds the library and its programs with plain make. It also works on its own, without `Config.pl`. |
| `src/models/axisymmetric_mhd/tests/test_table.txt` | The list of tests: group, name, time limit, predecessors, command. |

**Build.**

```
./Config.pl -application=test/axisymmetric-mhd -spice-path=nospice -spice-kernels=nospice
make -j 8 amps
```

- The library's sources are compiled where they are, in `src/models/axisymmetric_mhd`, with the C++ compiler of the AMPS configuration and the library's own fixed flags (`-std=c++17 -O3 -fno-fast-math -ffp-contract=off`). The objects and programs go under `build/main/`, so the source directory stays clean. These are the rules of §3.9 of the link proposal; the same makefile would later serve the link to the SEP model.
- **The test programs stay separate programs.** They are not folded into `amps`, for three reasons:
  - several tests start `amhd-run` and `amhd-inspect` and judge what those programs do;
  - the independent references must stay programs that contain no solver code;
  - one test proves that the reader of the archive links without the writer.
- `amps` holds no solver code. It is linked with the AMPS core, as every application is, and uses none of it.

**Run.**

```
./amps --tier nightly --jobs 4 --out <directory>
./amps --group planar-release --out <directory>
./amps --list
```

The runner does what CTest does today:

- reads the test table and starts each test program as its own process;
- keeps the order: the start of a group first, its receipt last, predecessors before their dependants;
- runs up to the given number of tests at a time, and stops a test that exceeds its time limit;
- keeps the output of every test in its own log;
- writes a summary, and one result row per test in the form the nightly routine reads;
- ends with status 0 only when every receipt is as recorded.

**Variants.** The same makefile builds the library without the solar part and with the sanitizers into their own object directories. The three tests that call CMake today call make.

### 3.3 How it enters the nightly routine

- **Recommended: one command runner,** as the ECSIM field-solver tests are run. It runs `Config.pl` and `make amps`, then starts the built `amps` with `--tier nightly`, and the routine reads the rows from `results.jsonl`. One compilation a night, one row per test.
- **The alternative: blocks of `MakefileTest/Table`,** one per tier, each with its own compilation. This is the form of the older tests. A block is only PASS or FAILED as a whole, so the single tests and the recorded failures of section 3.4 are not seen in the report.
- `families.json` gets one family, proposed id `model-axisymmetric-mhd`, title "Axisymmetric MHD library (stand-alone)".

### 3.4 How the results are shown

- **One nightly row per test,** with the counts of the library rows it wrote. A build failure, a crash or a time limit is FAILED with `error:` before the reason, as the routine does for other runners. A row that the library marks SKIP stays SKIPPED with its reason. DIAGNOSTIC rows are information and are not counted.
- **Rows recorded as FAIL stay visible as failures.** Each is one row with the status FAILED and its reason. This follows the rule of this library and what the routine does for the expected failures of the Earth tests. There are 12 today:
  - 8 accepted limitations, with the reason "accepted limitation, recorded as FAIL" and the DECISIONS item: 2 in `planar-release`, 6 in `meridian`;
  - 4 rows of `qualification` that its inventory requires to be FAIL: two historical failures that the replay must reproduce, and two rows of the experimental shock-layer method. That group has no release vote.
- **One row per receipt.** It is PASS when exactly the recorded rows fail and nothing else changed, and FAILED otherwise. A new failure therefore flips a row that passed the night before, even though the family already shows recorded failures.

### 3.5 Equivalence, and what becomes of CMake

The make build is a new build of the same sources. Before it replaces CMake it must show three things on this machine:

1. **The same list.** `./amps --list` gives the tests that CTest lists: the same names, commands and time limits.
2. **The same numbers.** Every row of part 1 and of stage A is equal in name, status and measured value to the formal jobs `amhd-review.UyV8T8Ux` and `amhd-stage-a.3M5o3TCj`, and the short tests of stage B to the run of record `amhd-stage-b.kVHLOclh`.
3. **The same refusals.** A failing test, a missing row and a test over its time limit are reported as such, not as PASS.

Until then CMake stays, and so do the runs of record. After it, the owner decides:

- **Retire CMake (recommended).** One build, one list of tests. The formal scripts then call the application. The CMake files are removed by a versioned decision.
- **Keep both.** Two builds and two lists that must be kept equal by a test.

### 3.6 New checks suggested

| | Check | What it shows | Cost |
|---|---|---|---|
| NT-A | The three builds of T0 | The code compiles clean; the build without the solar part holds no solar code; no memory or undefined-behaviour error in the short tests. The formal part-1 script already does all three. | about 10 min on four cores |
| NT-B | Digest watch: the SHA-256 of the solver data of five short decks against the last digests the owner approved for this machine and compiler | Any change of the solver's numbers, however small, with the commits since the last match. It is a change detector, not a physics test: the references of T2 and T3 stay the judges. A new digest is taken only on the owner's word. | under 1 min |
| NT-C | A second compiler | Portability | when a nightly machine has one; `passion` has only GCC 9.4 |

Run times are recorded by the routine for every row. No gate on speed is proposed: other runners load the machine at night.

### 3.7 Rules

- The nightly runs the same programs, rows, thresholds and inventories as the formal scripts. It adds no gate and changes none.
- A nightly result is development evidence. The runs of record stay the formal jobs, started on the owner's word.
- A failing night changes nothing by itself. No gate, inventory or digest is updated without the owner's decision.
- Output goes to the nightly's own directories. Nothing is written into the source tree or into the formal jobs under `test_output/axisymmetric_mhd/`.

### 3.8 Disk and cores

- T0 to T3 leave about 230 MB a night, which the routine prunes.
- T4 leaves 141 GB a run. The weekly runner must work under `/data` and delete the field archives once they are scored, keeping rows, receipts, logs and the surface tables.
- Four parallel tests are proposed. The tests are serial, and the machine has 36 cores shared with the other runners.

## 4. Steps

Each step ends with a report, and the next starts only with the owner's go-ahead.

| Step | Content | Touches |
|---|---|---|
| N0 | The decisions of section 5 | paper |
| N1 | The library's makefile for all its programs; the data of the example decks equal to the CMake build's | the library |
| N2 | The test table and the runner; the list equal to CTest's | the library, `test/srcAxisymmetricMHD/` |
| N3 | The application's input file; `Config.pl` and `make` on this machine; a trial by hand, compared row by row with the formal jobs (section 3.5) | `input/test/`, `test/srcAxisymmetricMHD/` |
| N4 | The runner and the family in `utility/nightly/`; `amps-nightly check` | `utility/nightly/` |
| N5 | The owner commits and pushes; the first nights are watched | the owner |
| N6 | The decision on CMake; the formal scripts call the application | the library |
| N7 | The digest watch; T4 in the long routine once stage B's open questions are decided | the library, `utility/nightly/` |

## 5. Decisions asked of the owner

| | Question | Recommendation |
|---|---|---|
| NT-01 | How the application enters the nightly | As one command runner that runs `Config.pl` and `make amps` and then the built `amps`; not as blocks of `MakefileTest/Table` (section 3.3) |
| NT-02 | What runs every night | T0 to T3: about 2.2 hours on four cores |
| NT-03 | The short solar tests every night (T3b) | Yes, without the group's receipt |
| NT-04 | The full solar group weekly (T4) | Later, after the open questions of stage B are decided |
| NT-05 | How accepted limitations and other rows recorded as FAIL are shown | As FAILED with the reason, plus one receipt row per group (section 3.4) |
| NT-06 | One nightly row per test, or one per library row (about 450) | Per test, with the counts |
| NT-07 | The digest watch (NT-B) | Yes, as a change detector only |
| NT-08 | The family's id and title | `model-axisymmetric-mhd`, "Axisymmetric MHD library (stand-alone)" |
| NT-09 | Cores | Four parallel tests |
| NT-10 | CMake and CTest: replaced by make and the runner, as an amendment of the parent proposal | Yes, in the order of section 3.5: CMake is retired only after the make build has reproduced the formal jobs |
| NT-11 | The application's name and place | `test/srcAxisymmetricMHD`, input file `input/test/axisymmetric-mhd.input` |
| NT-12 | The test programs: separate programs started by `amps`, or all folded into `amps` | Separate programs (section 3.2) |
