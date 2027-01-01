# AMPS ideal-MHD library (`src/models/axisymmetric_mhd`): user and developer manual

**Scope of this manual: part 1, the planar pack, and the experimental code of part 2.** Chapters 1 to 10 cover owner decision 01, part 1, granted on 2026-12-18. Part 2 was granted by the owner in two stages (DECISIONS item 20): [Chapter 11](#11-part-2-stage-a-the-spherical-meridian-library-experimental) covers stage A and [Chapter 12](#12-part-2-stage-b-the-solar-packs-the-cap-run-tracking-and-the-series-archive-experimental) stage B, both EXPERIMENTAL. The code documented here is the code in this directory. Where the code differs from the proposal `AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md` ("the proposal"), this manual describes the code; the differences are listed in [Section 10](#10-implementation-notes).

The current verification results and the capability label are kept in `STATUS.md`. The decision record and the implementation choices are in `DECISIONS.md`. This manual does not report results; it explains how to produce and read them.

---

## Contents

1. [Purpose and scope](#1-purpose-and-scope)
2. [Building](#2-building)
3. [Physical model and units](#3-physical-model-and-units)
4. [API reference](#4-api-reference)
5. [Worked examples](#5-worked-examples)
6. [The `amhd-run` driver](#6-the-amhd-run-driver)
7. [Verification system](#7-verification-system)
8. [Extending the library](#8-extending-the-library)
9. [Troubleshooting](#9-troubleshooting)
10. [Implementation notes](#10-implementation-notes)
11. [Part 2, stage A: the spherical-meridian library (EXPERIMENTAL)](#11-part-2-stage-a-the-spherical-meridian-library-experimental)
12. [Part 2, stage B: the solar packs, the cap run, tracking and the series archive (EXPERIMENTAL)](#12-part-2-stage-b-the-solar-packs-the-cap-run-tracking-and-the-series-archive-experimental)

---

## 1. Purpose and scope

### 1.1 What the library is

This is a standalone C++17 library for ideal, non-relativistic, single-fluid MHD in SI units, in namespace `AMPS::MHD`. Part 1 provides the **planar pack**:

- a one-dimensional planar finite-volume solver with:
  - HLL and HLLD face fluxes;
  - piecewise-constant or MC-limited reconstruction;
  - forward Euler or two-stage SSP Runge-Kutta (SSP-RK2) time integration;
  - atomic step rejection with timestep halving;
  - compensated conservation ledgers;
  - a rigidly translating grid and a moving reflecting wall (proposal §§7, 9.1, A2, A3);
- the frozen planar benchmark BDAY-PMHD01 to PMHD04 (§10);
- the sudden-start piston (§9.2) and the smoothly ramped piston (§9.3);
- the separate HLLD degeneracy exercise on planar faces (§7);
- an independent reference library, `reference/`, in namespace `AMPS::MHD::Reference`. It contains exact jump and piston solutions, an exact gas Riemann solver, a front locator and a Lagrangian piston code;
- a strict `key=value` configuration parser (Appendix B1), SHA-256 and JSON result rows;
- two programs:
  - `amhd-run`, an offline driver for the two planar problems;
  - `amhd-receipt`, which sets up run directories and checks receipts;
- four test groups. Each group has a mandatory receipt check (Appendix E2/E4).

### 1.2 What is not implemented

Part 2 was granted in two stages on 18 December 2026 (DECISIONS item 20). **Stage A meets its gate with six accepted limitations: the receipt of the formal run of 20 December 2026 reads PASS WITH 6 ACCEPTED LIMITATIONS (DECISIONS item 29). That is not a clean pass, and the stage A code keeps the label EXPERIMENTAL.** Chapters 1 to 10 describe the qualified planar library; [Chapter 11](#11-part-2-stage-a-the-spherical-meridian-library-experimental) describes the stage A code, which is experimental. `STATUS.md` lists what exists and what has been run.

- *Stage A, gate met with six accepted limitations:* the meridian mesh, the staggered fluxes, the two-dimensional update with restart, the `axial_wave` and `magnetic_ring` packs, the archive with its reader, writer and `amhd-inspect`, and the two independent references exist and compile. The mesh and the staggered fluxes have been measured against their oracle. **The two-dimensional update does not meet all its gates:** the gates of DECISIONS item 21 were approved on 20 December 2026, the tests were first run that day, and six rows fail: the order of accuracy of smooth waves on the coarsest mesh pair, and the total angular momentum of the torsional wave. The owner accepted the six as limitations, and they stay FAIL on record (DECISIONS item 29; [Section 11.10](#1110-verification-the-group-meridian)). The formal run gives 72 PASS and 6 FAIL of 78 rows (`STATUS.md`). The two-dimensional path of `amhd-run` exists and is experimental ([Section 11.11](#1111-two-dimensional-runs-with-amhd-run)). The stage A path does not write the series archive ([Section 11.12](#1112-not-implemented-in-stage-a)); the cap path of stage B does ([Chapter 12](#12-part-2-stage-b-the-solar-packs-the-cap-run-tracking-and-the-series-archive-experimental)). Do not use any of it for science.
- *Stage B, in progress:* the verification wind, the cap (`solar-cap-1`), matched columns, and shock and contact tracking. The owner approved its gates on 20 December 2026 (DECISIONS item 30) and the row inventory `tests/expected/solar.txt` is frozen. Stage B is not qualified: its current formal run, on 22 to 23 December 2026, has 129 PASS and 5 FAIL of 134 rows and a receipt that reads FAIL (`STATUS.md`). Eleven of the rows are those of a comparison with a finer mesh (DECISIONS item 38): nine pass, and two fail on the flank of the shock front. It was made with the shock-front switch, the cure of the shock-front instability of the first formal run, which the owner approved on 22 December 2026 (DECISIONS item 35). The switch stays off unless a deck or a caller states it. Its seventeen rows pass in that run; the five rows that fail are comparisons of the shock between meshes. A build with `AMHD_SOLAR=1` runs the deck `solar-cap-1`; see [Chapter 12](#12-part-2-stage-b-the-solar-packs-the-cap-run-tracking-and-the-series-archive-experimental).

The following await separate owner decisions:

- SEP coupling (Appendix D) and any consumer of the archive;
- any use of MPI beyond development evidence: with `AMHD_MPI=1` the two-dimensional solver runs on several processes ([Section 11.11.11](#111111-several-processes)), but such runs qualify nothing;
- installation and package export.

Do not link this library into an AMPS application. That use is not authorized (§3.5; Appendix F rows 01 and 11). [Section 5.4](#54-linking-from-another-amps-application) describes only the build mechanics, for use after such a decision is made.

### 1.3 Status semantics

The library and its tests use five row statuses:

| Status | Meaning |
|---|---|
| `PASS` | The declared criterion was evaluated and met. |
| `FAIL` | The test ran and the criterion was not met. |
| `ERROR` | Infrastructure, runtime or numerical-path failure prevented an evaluation (for example, the column refused to advance). |
| `SKIP` | A required predecessor, reference or capability was unavailable. A `SKIP` is never a `PASS`, and the receipt treats it as blocking. |
| `DIAGNOSTIC` | A measurement without a vote: for example, the §9.2 wall-heating row or the §10 diagnostic matrix. |

Under the §10 disposition, a mandatory FAIL leaves package P4 open and labels the candidate EXPERIMENTAL.

**Qualified scope (owner decision, DECISIONS item 19).** The default scheme `hlld2` is qualified for **smoothly driven shocks and contacts**.

- A shock started from a jump in the initial data is outside that scope. The scheme then leaves a start-up entropy wave on the downstream material trajectory: a density deficit at fixed pressure, velocity and field.
- Its size in the frozen §10 cases at 6,400 cells is 0.081 (PMHD01) and 0.033 (PMHD02), against the 0.015 local gate. The two rows stay `FAIL` on record as **accepted limitations** ([Section 7.3](#73-inventories-and-status-vocabulary)).
- Rule for users: initial data must not contain an unresolved shock jump, and a captured shock must not be remapped onto another mesh. Otherwise the result carries this wave. A restart from an accepted state does not create it.
- The opt-in correction `shock-layer` removes the wave for an isolated plane fast shock, but it is experimental and has no release vote ([Section 4.3.6](#436-stage-flux-corrections-amps_mhdflux_correctionhpp)).

`STATUS.md` carries the measured values and the current labels. Nothing in this manual is a verification result.

### 1.4 Directory layout

| Path | Contents |
|---|---|
| `include/amps_mhd/` | Public core headers: `status.hpp`, `state.hpp`, `riemann.hpp`, `face_solver.hpp`, `planar_column.hpp`, `config.hpp`, `sha256.hpp`, `result_row.hpp`. Stage A (experimental): `meridian_mesh.hpp`, `meridian_induction.hpp`, `meridian_solver.hpp`, `meridian_restart.hpp`. Stage B (experimental): `meridian_audit.hpp`, `meridian_series.hpp`. Since steps MP1 and MP2a of the parallelization proposal: `meridian_window.hpp`, a rectangle of cells of a meridian mesh, and `meridian_layout.hpp`, how a mesh is cut into such rectangles ([Section 11.5](#115-amps_mhdmeridian_solverhpp-the-update)). |
| `src/` | Core implementation: `riemann.cpp`, `face_solver.cpp`, `solvers/`, `planar_column.cpp`, `config.cpp`, `sha256.cpp`, `result_row.cpp`. Stage A: `meridian_mesh.cpp`, `meridian_induction.cpp`, `meridian_solver.cpp`, `meridian_restart.cpp`. Stage B: `meridian_audit.cpp`, `meridian_series.cpp`. Since step MP1: the private header `meridian_transport.hpp`, which is not installed with the public headers. |
| `problems/planar/` | The planar pack, `amps_mhd/problems/planar.hpp` (namespace `AMPS::MHD::Planar`). |
| `problems/meridian/` | Stage A packs `axial_wave` and `magnetic_ring`, `amps_mhd/problems/meridian.hpp` (namespace `AMPS::MHD::Meridian`). |
| `problems/solar/` | Stage B, only with `AMHD_SOLAR=1`: the solar packs, `amps_mhd/problems/solar.hpp`, and the deck layer of `solar-cap-1`, `amps_mhd/problems/solar_deck.hpp` (namespace `AMPS::MHD::Solar`). |
| `archive/` | Stage A: the portable archive `amhd-series-1` (codec, reader, writer, `amhd-inspect`); own `README.md`. Stage B adds the ledger replay of `amhd-inspect` (`apps/replay_ledger.hpp`, `apps/replay_ledger.cpp`). Its two checks for the test table: `tests/check_sources.sh` and `tests/check_reader_independence.sh`. |
| `analysis/` | Read-only scoring operators: `planar_metrics.hpp` and `characteristics.hpp` (namespace `AMPS::MHD::Analysis`). Stage B: `ideal_jump.hpp`, `meridian_tracker.hpp`, `region_map.hpp`, `cap_metrics.hpp`. |
| `reference/` | The independent reference library and its programs. See `reference/README.md`. Stage A adds `reference/geometry/` (quadrature oracle) and `reference/cylindrical/` (ring reference). Stage B adds, only with `AMHD_SOLAR=1`, `reference/radial/` (R1), `reference/solar/` (R2 and R4) and `reference/manufactured/` (R3). |
| `mpi/` | Since step MP3, only with `AMHD_MPI=1`: the library `amhd_mpi`, `amps_mhd/mpi_process_group.hpp`, which implements `amps_mhd/process_group.hpp` on an MPI communicator. No other source file calls MPI, but for a few lines of `apps/run.cpp`. |
| `apps/` | `run.cpp` (`amhd-run`) and `receipt.cpp` (`amhd-receipt`). Stage B: `run_solar.cpp`, the cap path of `amhd-run` (only with `AMHD_SOLAR=1`). |
| `examples/` | `planar-brio-wu.in`, `planar-piston-ramp.in` and `planar-fast-shock.in`. Stage B: `solar-cap-1.in`. |
| `tests/` | Verification programs, `tests/support/`, inventories in `tests/expected/`, and `run_review.sh`. Stage B: `test_solar_*.cpp`, `test_region_map.cpp`, `test_cap_metrics.cpp`, `run_cap_campaign.sh`, `run_stage_b.sh`, the inventory `expected/solar.txt`, and `support/solar_fixtures.hpp` and `support/cap_campaign_matrix.hpp`. The test table `test_table.txt` and the shell scripts that it calls: `check_placeholders.sh`, `run_lagrangian_reference.sh`, `ring_solar_off_digest_make.sh` and `scope_solar_off_build_make.sh` ([Section 7.10](#710-the-test-table-and-the-runner)). |
| `makefile` | The build, for GNU make: every library and program ([Section 2.9](#29-the-makefile-goals-build-tree-and-rules)). It runs no test. |
| `README.md`, `STATUS.md`, `DECISIONS.md` | Overview, current results and the decision record. |

---

## 2. Building

### 2.1 Requirements

- GNU make 3.81 or newer. The build was tested with GNU Make 4.2.1.
- A C++17 compiler. The build was tested with GCC 9.4.0. Flags are given in GCC/Clang syntax.
- A POSIX shell with `find`, `sed`, `sort`, `tr`, `xargs`, `cmp`, `cp`, `printf` and a SHA-256 program (`sha256sum`, or `shasum`).
- Linux or another POSIX system:
  - result rows record the executable through `/proc/self/exe`;
  - `amhd-receipt --wrap` uses `fork`/`exec`;
  - directory handling uses POSIX calls.
- No third-party libraries.

CMake is not needed. Until 28 December 2026 the library had a second build, with CMake and CTest. It was retired in step N6 of the nightly-test proposal (DECISIONS items 56, 59 and 60), and its files can be read in commit `09aa002`. The runs of record up to that day were made with it; the formal scripts in their make form reproduce them (DECISIONS item 60).

### 2.2 Build and test

The library is built by its own `makefile`, and the tests are run by the runner of the AMPS test application `test/axisymmetric-mhd` ([Section 7.10](#710-the-test-table-and-the-runner)). From the AMPS root:

```bash
m=src/models/axisymmetric_mhd
mkdir -p test_output/axisymmetric_mhd
job=$(mktemp -d test_output/axisymmetric_mhd/my-job.XXXXXXXX)
make -f "$m/makefile" AMHD_BUILD="$PWD/$job/build" -j 4
c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -o "$job/amps" test/srcAxisymmetricMHD/main.cpp
for g in general bounded planar-release qualification; do
  "$job/amps" --build "$PWD/$job/build" --group "$g" --output-on-failure
done
```

`tests/run_review.sh` runs the whole E2 sequence in its part-1 form ([Section 7.9](#79-the-review-script)). [Section 7.11](#711-the-tests-as-an-amps-test-application) shows how AMPS builds the runner and the library with `Config.pl` and `make amps`.

Without `AMHD_BUILD_TYPE` the build is `Release`.

### 2.3 Options

The options are make variables. Every one is recorded in `<build>/identity/build_config.txt`, and a change of any of them in the same build directory builds everything again.

| Variable | Default | Effect |
|---|---|---|
| `AMHD_BUILD` | none; required | The build directory. It must lie outside the library. Nothing is written anywhere else. |
| `AMHD_CXX` | `c++`; `mpicxx` with `AMHD_MPI=1` | The compiler command. |
| `AMHD_BUILD_TYPE` | `Release` | `Release` compiles with `-O3 -DNDEBUG`, `Debug` with `-g`. |
| `AMHD_SOLAR` | `1` | `1` builds the solar packs, the deck layer of `solar-cap-1`, the stage B references, the cap path of `amhd-run` and the test programs of the group `solar` (all part 2, stage B, EXPERIMENTAL; [Chapter 12](#12-part-2-stage-b-the-solar-packs-the-cap-run-tracking-and-the-series-archive-experimental)). With `0` none of it is compiled, and `amhd-run` refuses `solar-cap-1` as not enabled. Part 1 contains no solar pack. E2 builds the library both ways (`no-sun`) to show that the planar and general groups do not depend on solar code. |
| `AMHD_SANITIZE` | `0` | `1` adds AddressSanitizer and UndefinedBehaviorSanitizer at compile and link time ([Section 2.6](#26-sanitizer-build)). The formal sanitizer build also sets `AMHD_BUILD_TYPE=Debug`. |
| `AMHD_MPI` | `0` | `1` adds the library `amhd_mpi` and makes `amhd-run` an MPI program that can cut a two-dimensional mesh over several processes ([Section 11.11.11](#111111-several-processes); EXPERIMENTAL, step MP3, DECISIONS item 79). `AMHD_CXX` must then find `mpi.h`; its default becomes `mpicxx`. With `0` nothing of MPI is compiled, and that is the build of every formal run. |
| `AMHD_REFERENCE_OPT_FLAG` | `-O2` | Optimisation of the reference libraries. |
| `AMHD_CYLINDRICAL_OPT_FLAG` | `-O3`; `-O1` in a Debug build | Optimisation of the cylindrical reference. |
| `AMHD_LDLIBS` | empty | Appended to every link line. |
| `AMHD_VERBOSE` | `0` | `1` shows every command. |

There is no switch for the tests: the goal `all` builds the test programs with everything else, and the goal `libraries` builds only the static libraries ([Section 2.9](#29-the-makefile-goals-build-tree-and-rules)).

### 2.4 Compiler flags

The makefile fixes `-std=c++17`, without GNU extensions, and gives every library and program these flags:

```text
-Wall -Wextra -Werror -pedantic          warnings are errors
-fno-fast-math -ffp-contract=off         binary64 arithmetic, no FMA contraction (A2)
-fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all
                                          only with AMHD_SANITIZE=1 (also at link time)
```

`-ffp-contract=off` makes results independent of whether the target has FMA instructions. The bitwise tests, such as uniform preservation and the exterior ghost round trip, depend on this flag.

There are three flag sets. The library, the archive layer and their tests take the build-type flags of [Section 2.3](#23-options). The independent references (planar, geometry, radial, solar, manufactured) add `AMHD_REFERENCE_OPT_FLAG`, and the cylindrical reference adds `AMHD_CYLINDRICAL_OPT_FLAG`; each comes after the build-type flags, so it wins. In a Debug build the cylindrical reference is also compiled with range-checked array access (`-DAMHD_CYLINDRICAL_BOUNDS_CHECK`). The makefile stops when the compiler command or one of the two optimisation variables asks for `-ffast-math` or `-Ofast`, and the reference sources refuse `__FAST_MATH__` at compile time.

### 2.5 Targets and dependency graph

The kinds and the words PUBLIC and PRIVATE in the tables below are those of the former CMake build. The makefile keeps the same targets with the same sources, include directories and libraries ([Section 2.9](#29-the-makefile-goals-build-tree-and-rules)).

| Target | Kind | Sources | Public include directory | Links (PUBLIC) |
|---|---|---|---|---|
| `amhd_types` | INTERFACE | headers only | `include/` | none |
| `amhd_common` | STATIC | `src/config.cpp`, `src/sha256.cpp`, `src/result_row.cpp` | (via `amhd_types`) | `amhd_types` |
| `amhd_solver` | STATIC | `src/riemann.cpp`, `src/face_solver.cpp`, `src/solvers/hll.cpp`, `src/solvers/hlld.cpp`, `src/flux_correction.cpp`, `src/corrections/shock_layer.cpp`, `src/planar_column.cpp` | (via `amhd_types`) | `amhd_types` |
| `amhd_problems` | STATIC | `problems/planar/planar.cpp` | `problems/planar/include/` | `amhd_solver` |
| `amhd_analysis` | STATIC | `analysis/planar_metrics.cpp`, `analysis/characteristics.cpp` | `analysis/include/` | `amhd_problems` |
| `amhd_reference` | STATIC | `reference/src/*.cpp` | `reference/include/` | none; never links the solver |
| `amhd-run` | program | `apps/run.cpp` | | `amhd_problems`, `amhd_common`; with `AMHD_MPI=1` also `amhd_mpi` |
| `amhd_mpi` | STATIC, only with `AMHD_MPI=1` | `mpi/src/mpi_process_group.cpp` | `mpi/include/` | `amhd_types` |
| `amhd-receipt` | program | `apps/receipt.cpp` | | `amhd_common` |
| `amhd-lagrangian-piston`, `amhd-reference-check-piston` | programs | `reference/apps/` | | `amhd_reference` |
| `amhd_test_support` | STATIC (tests) | `tests/support/*.cpp` | `tests/` | `amhd_analysis`, `amhd_common`, `amhd_reference` |
| `amhd-planar-benchmark`, `amhd-piston`, `amhd-test-column`, `amhd-test-flux-correction` | programs (tests) | `tests/*.cpp` | | `amhd_test_support` |
| `amhd-test-face-kernel`, `amhd-test-degeneracy` | programs (tests) | `tests/*.cpp` | | `amhd_solver` |
| `amhd-test-solver-registry` | program (test) | `tests/test_solver_registry.cpp` | | `amhd_problems` |
| `amhd-startup-study` | program (diagnostic; no test row) | `tests/startup_study.cpp` | | `amhd_test_support` |
| `amhd-test-config` | program (test) | `tests/test_config.cpp` | | `amhd_common` |

The dependency graph:

```text
amhd_types (include/)
  ├── amhd_common  ── config, sha256, result rows
  └── amhd_solver  ── face-solver interface and registry, built-in solvers,
        │              SolveFace front end, stage-flux corrections, planar column
        └── amhd_problems (planar pack)
              └── amhd_analysis (scoring, characteristics)

amhd_reference (independent; no edge to the solver)

amhd_test_support = amhd_analysis + amhd_common + amhd_reference
```

The reference reads nothing from `include/`, `src/`, `problems/`, `analysis/` or `tests/`. The test adapters in `tests/support/oracle_adapter.cpp` are the only place where reference results meet candidate results.

**Part 2, stage B (EXPERIMENTAL).** Stage B adds the following targets and sources ([Section 12.13](#1213-files-and-targets-added-by-stage-b) lists its files). The solar targets exist only with `AMHD_SOLAR=1`.

| Target | Kind | Stage B sources | Links | Built |
|---|---|---|---|---|
| `amhd_solver` | STATIC | adds `src/meridian_audit.cpp` | as before | always |
| `amhd_analysis` | STATIC | adds `analysis/ideal_jump.cpp`, `analysis/meridian_tracker.cpp`, `analysis/region_map.cpp`, `analysis/cap_metrics.cpp` | as before | always |
| `amhd_meridian_series` | STATIC | `src/meridian_series.cpp` | `amhd_solver`, `amhd_analysis`, `amhd_writer` (PUBLIC) | always |
| the source identity | a rule run at every call of make | the makefile writes `<build>/generated/amps_mhd/source_identity.hpp` ([Section 12.13](#1213-files-and-targets-added-by-stage-b)) | – | always |
| `amhd_problems_solar` | STATIC | `problems/solar/solar.cpp`; public include directory `problems/solar/include/` | `amhd_solver` (PUBLIC) | `AMHD_SOLAR=1` |
| `amhd_solar_deck` | STATIC | `problems/solar/solar_deck.cpp` | `amhd_problems_solar`, `amhd_common` (PUBLIC) | `AMHD_SOLAR=1` |
| `amhd-run` | program | adds `apps/run_solar.cpp` | adds `amhd_solar_deck`, `amhd_meridian_series` (PRIVATE); includes the source identity | `AMHD_SOLAR=1` (the program itself is always built) |
| `amhd_reference_radial`, `amhd_reference_solar`, `amhd_reference_manufactured` | STATIC | `reference/radial/`, `reference/solar/`, `reference/manufactured/` | `amhd_reference` (its error type) only; never the solver | `AMHD_SOLAR=1` |
| `amhd-radial-pulse` | program | `reference/radial/apps/amhd_radial_pulse.cpp` | `amhd_reference_radial` | `AMHD_SOLAR=1` |
| `amhd-test-solar-*` | programs (tests) | `tests/test_solar_*.cpp` | see the makefile (`make print-build`) | `AMHD_SOLAR=1` |
| `amhd-test-parallel`, `amhd-test-parallel-seams` | programs (tests), step MP4 ([Section 7.13](#713-the-groups-parallel-and-parallel-mpi)) | `tests/test_parallel.cpp`, `tests/test_parallel_seams.cpp`, both with `tests/support/parallel_cases.hpp` | see the makefile; the second compiles `src/meridian_solver.cpp` into itself | `AMHD_SOLAR=1` |
| `amhd-test-parallel-mpi`, `amhd-test-parallel-seams-mpi`, `amhd-test-parallel-run` | programs (tests), step MP4 | `tests/test_parallel_mpi.cpp`, `tests/test_parallel_seams.cpp`, `tests/test_parallel_run.cpp` | the first two also `amhd_mpi`; the third holds nothing of MPI and starts `amhd-run` with the launcher | `AMHD_SOLAR=1` and `AMHD_MPI=1` |
| `amhd-test-region-map` | program (test) | `tests/test_region_map.cpp` | `amhd_analysis` | always |
| `amhd-test-cap-metrics` | program (test) | `tests/test_cap_metrics.cpp` | `amhd_analysis` | always |

### 2.6 Sanitizer build

The E2 contract requires a separate debug build with sanitizers:

```bash
make -f "$m/makefile" AMHD_BUILD="$PWD/$job/sanitize" AMHD_BUILD_TYPE=Debug AMHD_SANITIZE=1 -j 4
"$job/amps" --build "$PWD/$job/sanitize" --group general --output-on-failure
"$job/amps" --build "$PWD/$job/sanitize" --group bounded --output-on-failure
```

`-fno-sanitize-recover=all` makes every UBSan finding fatal. A wrapped unit test that is killed this way exits with a status other than 0 or 1, and its row becomes `ERROR`. The sanitizer flags reach every library and program, the references included ([Section 2.4](#24-compiler-flags)).

### 2.7 Why the default AMPS build is unaffected

The library is opt-in:

- The AMPS `Makefile` compiles only the source directories it lists explicitly. `src/models/axisymmetric_mhd` is not among them, and nothing here is installed or exported. The one exception is the test application `test/axisymmetric-mhd`, whose own makefile calls the library's makefile ([Section 7.11](#711-the-tests-as-an-amps-test-application)).
- `ampsConfig.pl` copies the whole source tree into the AMPS build tree (`cp -r src/* $BuildDir`, about line 176). It then rewrites two placeholder tokens in every copied file (`RecursiveSubstitute`, about lines 1245–1246). The tokens are written in this manual as **dollar-PREFIX-colon** and **dollar-ERRORLOG** so that this manual cannot trip that rewrite.
  - The copied library files contain neither token, so the copy is inert.
  - The test `general.no_amps_placeholders` (`tests/check_placeholders.sh`) enforces this. It searches every file under the library's source directory recursively and fails if a token appears. The script builds the two token strings from pieces, so it does not contain them either.

Consequences for contributors:

1. Never write either token literally in any file under `src/models/axisymmetric_mhd`, including comments, documentation and test data.
2. Put build directories outside the source tree (for example, under `test_output/`). The makefile refuses a build directory inside the library; a build directory elsewhere inside `src/` would be copied by `ampsConfig.pl`.

### 2.8 Installing

There are no install or export rules. Use the libraries from the build tree ([Section 5.4](#54-linking-from-another-amps-application)).

### 2.9 The makefile: goals, build tree and rules

The file `makefile` in the library root is the build of the library. It was added so that the AMPS make build and the nightly tests can build the library without CMake (DECISIONS items 49 to 51), and it has been the only build since the retirement of CMake (DECISIONS items 59 and 60).

- It builds every static library, every program and every header check.
- It runs no test. The tests, their groups, order and time limits are in the test table `tests/test_table.txt`, and the runner of [Section 7.10](#710-the-test-table-and-the-runner) runs them.
- The AMPS build calls it in one case only: for the test application `test/axisymmetric-mhd`, whose makefile runs it ([Section 7.11](#711-the-tests-as-an-amps-test-application)). No other application builds the library.

**Use.** From the AMPS root:

```bash
m=src/models/axisymmetric_mhd
b=$PWD/test_output/axisymmetric_mhd/my-make-build    # any directory outside the library
make -f "$m/makefile" AMHD_BUILD="$b" -j 4            # everything
make -f "$m/makefile" AMHD_BUILD="$b" amhd-run        # one target and what it needs
make -f "$m/makefile" AMHD_BUILD="$b" print-build     # what would be built, one line per target
make -f "$m/makefile" help
```

| Goal | Effect |
|---|---|
| `all` (default) | Builds every library, program and header check. |
| `libraries` | Builds the static libraries only. |
| a target name, such as `amhd-run` or `amhd_solver` | Builds that target. A program is built with the libraries it links; a library is built alone ([Section 5.4](#54-linking-from-another-amps-application)). The names are those of [Section 2.5](#25-targets-and-dependency-graph). |
| `print-build` | Prints one line per target: kind, flags, definitions, include directories, sources and libraries. It builds nothing. |
| `clean` | Removes the files that the makefile creates in the build directory, each by its name, and nothing else. |
| `help` | Prints the goals and variables. It needs no build directory. |

The variables are those of [Section 2.3](#23-options). The warning flags, `-std=c++17`, `-fno-fast-math` and `-ffp-contract=off` are fixed, as in [Section 2.4](#24-compiler-flags). A compiler warning is an error.

**The build tree** keeps the layout of the former CMake build tree, so that every program is where the test table and the formal scripts look for it:

| Path under the build directory | Contents |
|---|---|
| `amhd-run`, `amhd-receipt`, `amhd-test-*` and the other programs of the library root | Programs. |
| `archive/`, `reference/` and its subdirectories | Programs and libraries of the sub-packages. |
| `lib*.a` | Static libraries. |
| `obj/<target>/` | Object files, one directory per target. |
| `generated/amps_mhd/source_identity.hpp` | The identity of the sources that `amhd-run` records in a manifest ([Section 12.9](#129-running-a-cap-with-amhd-run)). |
| `identity/` | The digests behind that identity and the record of the configuration, `build_config.txt`. |
| `results/<group>/` | Written by the tests, not by the build ([Section 7.4](#74-row-fields-and-where-results-go)). |

**Rules of use.**

1. *One build directory per variant.* The variables are recorded in `identity/build_config.txt`. If a later call uses other values in the same directory, everything is built again, so objects of two variants are never mixed.
2. *The build directory lies outside the library.* A directory inside it would be counted in the digest of the sources and copied by `ampsConfig.pl` ([Section 2.7](#27-why-the-default-amps-build-is-unaffected)).
3. *The source identity is taken again at every call.* It is a digest over every file of the library that is not Markdown. When a file changes, `amhd-run` is compiled again; when nothing changes, a second call builds nothing.

**Failure behaviour.** Make stops with a message, before anything is built, when:

- `AMHD_BUILD` is missing, lies inside the library or has a blank in its path;
- a switch has a value other than `0` or `1`, or `AMHD_BUILD_TYPE` is neither `Release` nor `Debug`;
- `AMHD_MPI=1` and the compiler command does not find `mpi.h`;
- the compiler command or one of the two optimisation variables asks for fast-math (`-ffast-math` or `-Ofast`);
- a library is missing from the makefile's link order, or one of its per-program link lists does not name exactly the libraries of that program.

**The per-program link lists.** For ten programs the makefile lists the libraries in the order the CMake build put them on the link line. With these lists the programs of the two builds were byte-identical, which was the check of step N1 (DECISIONS item 51). They are kept after the retirement of CMake, so that every program stays the one that was verified and that the runs of record used.

---

## 3. Physical model and units

### 3.1 Equations

The solver integrates the one-dimensional ideal-MHD equations in conservation form, in SI units. The variation is along $x$ only, and the cross-section is unit area:

$$
\partial_t \mathbf U + \partial_x \mathbf F(\mathbf U) = 0,
$$

$$
\mathbf U = \begin{pmatrix}\rho\\ \rho v_x\\ \rho v_y\\ \rho v_z\\ B_y\\ B_z\\ E\end{pmatrix},\qquad
\mathbf F = \begin{pmatrix}
\rho v_x\\
\rho v_x^2 + P_t - B_x^2/\mu_0\\
\rho v_x v_y - B_x B_y/\mu_0\\
\rho v_x v_z - B_x B_z/\mu_0\\
B_y v_x - B_x v_y\\
B_z v_x - B_x v_z\\
(E+P_t)v_x - B_x(\mathbf v\cdot\mathbf B)/\mu_0
\end{pmatrix}.
$$

The total pressure, the total energy density and the magnetic permeability are:

- $P_t = p + |\mathbf B|^2/(2\mu_0)$;
- $E = p/(\gamma-1) + \rho|\mathbf v|^2/2 + |\mathbf B|^2/(2\mu_0)$;
- $\mu_0 =$ `kMu0` $= 1.25663706212\times10^{-6}$ H m⁻¹ (CODATA 2018).

$B_x$ is uniform and constant: $\nabla\cdot\mathbf B=0$ in one dimension. It is a column parameter (`Bx_T`), not a state variable. There is no resistivity, viscosity, heat conduction or gravity.

### 3.2 Variables and units

| Quantity | Type / field | SI unit |
|---|---|---|
| density $\rho$ | `Primitive::rho`, `Conserved::rho` | kg m⁻³ |
| thermal pressure $p$ | `Primitive::p` | Pa |
| velocity $\mathbf v$ | `Primitive::v` | m s⁻¹ |
| magnetic field $\mathbf B$ | `Primitive::B`, `Conserved::B` | T |
| momentum density $\rho\mathbf v$ | `Conserved::m` | kg m⁻² s⁻¹ |
| total energy density $E$ | `Conserved::E` | J m⁻³ |
| column cell integrals per unit area | `PlanarCells::q[k][i]` | mass kg m⁻², momentum kg m⁻¹ s⁻¹, $B_y$/$B_z$ T m, energy J m⁻² |
| face fluxes | `FaceFlux` | mass kg m⁻² s⁻¹, momentum Pa, energy W m⁻², induction T m s⁻¹ |
| wall work | `PlanarColumn::wall_work_J_m2()` | J m⁻² |

Component order is fixed everywhere: `kMass=0, kMomX=1, kMomY=2, kMomZ=3, kBy=4, kBz=5, kEnergy=6`. Note that the energy component comes last in the column, unlike the vector above.

### 3.3 Wave speeds

The sound and Alfvén speeds are:

- $a^2=\gamma p/\rho$;
- $v_{An}^2 = B_n^2/(\mu_0\rho)$;
- $v_{At}^2 = B_t^2/(\mu_0\rho)$;
- $v_A^2=v_{An}^2+v_{At}^2$.

The fast and slow magnetosonic speeds are computed without cancellation:

$$
c_f^2 = \tfrac12\left[a^2+v_A^2+\sqrt{(a^2-v_A^2)^2+4a^2v_{At}^2}\right],\qquad
c_s = \frac{\sqrt{a^2 v_{An}^2}}{c_f}.
$$

The second form uses the identity $c_f^2c_s^2=a^2v_{An}^2$.

### 3.4 Frames and sign conventions

- **Laboratory frame.** Every conserved quantity, ledger entry and output position or velocity is in the laboratory (inertial) frame. `amhd-run` records this as `frame=controlled-inertial`.
- **Normal direction.** In the column the face normal is $+x$. A face flux is positive when it carries the quantity toward $+x$. The ledger counts receipts through the left face as positive inflow and through the right face as positive outflow.
- **Face-local components.** `riemann.hpp` takes states in face-local components $(n, t_1, t_2)$. In the column these are simply $(x, y, z)$.
- **Moving faces and grid.** The grid may translate rigidly with speed $w(t)$ along $+x$; all faces move together, so cell widths never change. Cells are updated with the relative flux $\mathbf G=\mathbf F-w\mathbf U$ (§9.1). No accelerating-frame body force is introduced. The geometric conservation law is satisfied exactly, because $\mathrm d(\Delta x)/\mathrm dt=0$.
- **Moving wall.** The left end can be an impermeable reflecting wall that moves with the grid (§9.1). The interior lies on the $+x$ side of the wall. Its normal stress is $p_w - B_n^2/(2\mu_0)$, and its work rate per unit area is $w\,[p_w-B_n^2/(2\mu_0)]$ (see [Section 4.3.4](#434-solvemovingwall)).

### 3.5 Internal Heaviside scaling of the face kernel

Inside `SolveFace` the field is rescaled to $b=B/\sqrt{\mu_0}$. In these units the magnetic pressure is $b^2/2$ and $\mu_0=1$. The kernel converts back to SI before returning: induction fluxes are multiplied by $\sqrt{\mu_0}$ to give T m s⁻¹. Callers see SI only.

### 3.6 The §10 normalization

`Planar::Units` holds the frozen §10 units:

| Symbol | Member | Value |
|---|---|---|
| $d$ | `d_kg_m3` | $10^{-17}$ kg m⁻³ |
| $u$ | `u_m_s` | $10^{6}$ m s⁻¹ |
| $L$ (reporting length) | `length_m` | $10^{9}$ m |
| $p_*=du^2$ | `p_Pa()` | $10^{-5}$ Pa |
| $B_*=\sqrt{\mu_0p_*}$ | `B_T()` | $3.544907702775913\times10^{-6}$ T |
| $\mu_0$ | `mu0` | `kMu0` |

Scaled errors divide each conserved cell average by its unit in the order (mass, momentum x, y, z, $B_y$, $B_z$, energy). The unit vector is $(d, du, du, du, B_*, B_*, p_*)$, which `component_scale()` returns.

Useful derived values:

- $\sqrt{\mu_0}=1.1209982435847077\times10^{-3}$ (one Heaviside field unit in tesla);
- the §9.1 piston ambient pressure is $p_1 = d a_1^2/\gamma = 1.176\times10^{-5}$ Pa.

### 3.7 Benchmark and piston constants

| Item | Value | Source |
|---|---|---|
| §10 domain, jump, end time | $[0, 2\times10^9]$ m, $7\times10^8$ m, 180 s | §10 |
| §10 shock speeds; contact speed | 2,600 km/s; 550 km/s | §10, E1 |
| §10 exclusion half-width | $1.6\times10^8$ m | §10 |
| §9.1 ambient | $\rho_1=d$, $a_1=U=1.4\times10^6$ m/s, $\gamma=5/3$, at rest, no transverse field | §9.1 |
| §9.1 normal fields | $B_n=0$ and $B_n=0.1B_*$ | §9.1 |
| Sudden-start Mach number | $M=1.8685170918213299$ from $U/a_1=2(M^2-1)/[(\gamma+1)M]$ | §9.2 |
| Sudden-start shock speed | $Ma_1 = 2{,}615{,}923.93$ m/s | §9.2 |
| Shock–piston separation at 180 s | $(Ma_1-U)\,180 = 218.866$ Mm | §9.2 |
| Compression; pressure ratio | $2.15138782$; $p_2/p_1 = 4.11419515$ | §9.2 |
| Ramp | $T_r = 40$ s, $x_w(180\,\mathrm s)=224$ Mm | §9.3 |

---

## 4. API reference

All declarations are in namespace `AMPS::MHD` unless stated otherwise. All quantities are SI.

### 4.1 `amps_mhd/status.hpp`: the error model

No function in the library throws for an expected failure. Fallible functions return `Result<T>` or `Status`.

#### `enum class Code`

| Value | Name | Meaning |
|---|---|---|
| 0 | `ok` | success |
| 1 | `invalid_input` | the caller supplied an impossible configuration or state |
| 2 | `unsupported` | the capability is not implemented or not authorized |
| 3 | `missing_coverage` | the requested time or space lies outside the supported data |
| 4 | `corrupt` | integrity failure in stored data |
| 5 | `singular` | a denominator vanished beyond its documented limit |
| 6 | `nonphysical` | $\rho\le0$, $p\le0$, a non-finite value or unordered waves |
| 7 | `retry_step` | the candidate step was rejected; halve $\Delta t$ and retry |
| 8 | `exhausted` | retries are exhausted; the parent state is preserved |
| 9 | `generation_conflict` | stale or mismatched state generation (reserved; unused in part 1) |
| 10 | `io_failure` | file-system error |

`const char* CodeName(Code)` returns the name shown in the table.

#### `struct Error`

```cpp
struct Error {
  Code code = Code::invalid_input;
  std::string operation;      // e.g. "PlanarColumn::AdvanceTo"
  std::string detail;         // human-readable cause
  std::uint64_t epoch = 0;    // accepted steps when the error was raised
  std::int64_t index = -1;    // cell or face index, -1 if none
  int stage = -1;             // Runge-Kutta stage (0 or 1; -1 if none or initial)
  std::string Describe() const;
};
```

`Describe()` returns `"<code> in <operation>: <detail>"`, followed by `" [index N]"` if `index >= 0`, `" [stage S]"` if `stage >= 0` and `" [accepted steps E]"` if `epoch > 0`.

`Error MakeError(Code, std::string operation, std::string detail, std::int64_t index = -1, int stage = -1)` builds an error with `epoch = 0`.

#### `template <class T> class Result`

`Result<T>` holds either a `T` or an `Error` (a `std::variant`). It is implicitly constructible from either, so `return value;` and `return MakeError(...);` both work. Its members are:

- `ok()`;
- `value()`, with `const&`, `&` and `&&` overloads;
- `error()`.

Calling `value()` on an error, or `error()` on a value, throws `std::bad_variant_access`. Always test `ok()` first.

#### `class Status`

`Status` is the result type of operations that produce no value:

- `Status()` and `Status::Ok()` mean success;
- `Status(Error)` is implicit;
- the members are `ok()` and `error()`.

### 4.2 `amps_mhd/state.hpp`: SI state types

```cpp
constexpr double kMu0 = 1.25663706212e-6;            // H/m
struct Vec3 { double x = 0, y = 0, z = 0; };
double Dot(const Vec3&, const Vec3&);  double Norm2(const Vec3&);

struct Primitive { double rho = 0; double p = 0; Vec3 v; Vec3 B; };   // kg/m3, Pa, m/s, T
struct Conserved { double rho = 0; Vec3 m; double E = 0; Vec3 B; };   // kg/m3, kg/(m2 s), J/m3, T
```

| Function | Behaviour |
|---|---|
| `bool Finite(double / const Vec3& / const Primitive&)` | Every component is finite. |
| `bool Admissible(const Primitive& q)` | `Finite(q) && q.rho > 0 && q.p > 0`. |
| `double MagneticPressure(const Vec3& B, double mu0)` | $\lvert B\rvert^2/(2\mu_0)$ in Pa. |
| `Conserved ToConserved(const Primitive&, double gamma, double mu0)` | Conversion only, without validation. |
| `Result<Primitive> ToPrimitive(const Conserved& u, double gamma, double mu0, double* internal_fraction = nullptr)` | Recovers $p=(\gamma-1)(E-\rho v^2/2-B^2/2\mu_0)$. |
| `double FastSpeed(double rho, double p, double Bn, double Bt2sq, double gamma, double mu0)` | $c_f$ from [Section 3.3](#33-wave-speeds). `Bt2sq` is $B_t^2$ in T². No validation. |
| `double SlowSpeed(...)` (same arguments) | $c_s$ from [Section 3.3](#33-wave-speeds). |

`ToPrimitive` details:

- **Errors:** it returns `nonphysical` with one of these details:
  - `"non-finite conserved state"`;
  - `"non-positive density"`;
  - `"non-positive thermal pressure from energy recovery"`.
- **`internal_fraction`:** if non-null, it receives (internal energy)/$E$, or 0 if $E\le0$. It is written before the pressure check, so it is also set when the pressure check fails.

`class CompensatedSum` is a Neumaier compensated summation:

- `Add(x)` adds a term;
- `Value()` returns the sum plus the compensation;
- `AbsoluteScale()` returns $\sum|x|$ over the added terms.
- `AddWithScale(x, abs_operands)` adds `x` in the same compensated way and advances the absolute scale by `abs_operands` instead of |x|. Use it when `x` is itself a sum of signed operands, so that `AbsoluteScale()` stays the sum of the absolute operands when they cancel.

### 4.3 `amps_mhd/riemann.hpp`: the face kernel

The face kernel has two layers:

- **`SolveFace`** (`riemann.hpp`) is the single front end. It validates, reduces the request to a stationary face, calls a solver, checks the answer and applies the moving-face transform.
- **Face solvers** (`face_solver.hpp`) are objects implementing the `FaceSolver` interface, selected by name or by pointer. Nothing in the library switches on a solver kind; adding a solver needs no change to the front end, the column, `amhd-run` or the tests ([Section 4.3.5](#435-face-solvers-amps_mhdface_solverhpp)).

#### 4.3.1 Types

```cpp
// face_solver.hpp
enum class Branch : std::uint8_t {          // which state is sampled at x/t = 0 (face frame)
  left_exterior = 0,      // S_L >= 0
  hll_fan = 1,            // HLL intermediate state (also every HLL or fallback answer)
  left_star = 2,          // U*_L   (S_L < 0 <= S*_L)
  left_double_star = 3,   // U**_L  (S*_L < 0 <= S_M)
  right_double_star = 4,  // U**_R  (S_M < 0 <= S*_R)
  right_star = 5,         // U*_R   (S*_R < 0 < S_R)
  right_exterior = 6,     // S_R <= 0
  zero_bn_left_star = 7,  // HLLD with B_n == 0 exactly, U*_L
  zero_bn_right_star = 8, // HLLD with B_n == 0 exactly, U*_R
  unclassified = 9        // a solver that does not classify its fan
};                                          // BranchName(): the enumerator name; kBranchCount = 10

enum class FallbackReason : std::uint8_t {  // documented substitution (HLLD -> HLL); FallbackName()
  none = 0, singular_contact = 1, unordered_waves = 2,
  nonpositive_star = 3, nonfinite = 4, pressure_mismatch = 5,
  other = 6                               // reserved for a future solver's own documented reason
};                                          // kFallbackReasonCount = 7

// riemann.hpp

struct FaceInput {
  Primitive minus;               // state on the -n side, (n, t1, t2) components
  Primitive plus;                // state on the +n side
  double Bn_T = 0.0;             // shared normal field, T (minus.B.x and plus.B.x are ignored)
  double face_speed_m_s = 0.0;   // face velocity along n in the inertial frame
};

struct SolverOptions {
  FaceSolverPtr solver = DefaultFaceSolver();   // std::shared_ptr<const FaceSolver>; "hlld"
  double gamma = 5.0/3.0;
  double mu0 = kMu0;
};

struct FaceFlux {
  double mass;                     // kg m^-2 s^-1
  Vec3   momentum;                 // Pa, components (n, t1, t2)
  double energy;                   // W m^-2
  double induction_t1, induction_t2;   // T m s^-1
  double S_left, S_right, S_contact;   // face-frame signal speeds, m/s
  double max_signal_speed;         // max(|S_left|, |S_right|)
  Branch branch;                   // default unclassified
  FallbackReason fallback;         // default none
  bool degenerate_limit;           // the analytic limit for D_K ~ 0 was used
};
```

`S_contact` is 0 for HLL. For the HLLD exterior branches it is the upwind normal velocity, and otherwise it is $S_M$.

#### 4.3.2 `SolveFace`

```cpp
Result<FaceFlux> SolveFace(const FaceInput& in, const SolverOptions& opt);
```

It returns the **inertial-frame flux through a face moving with speed $w$**, that is, the relative flux $\mathbf F - w\mathbf U$ used in the finite-volume update.

The algorithm:

1. **Validation.**
   - `invalid_input` if `opt.solver` is null.
   - `invalid_input` unless `gamma` is finite and > 1 and `mu0` is finite and > 0. This refuses NaN and ±∞.
   - `nonphysical` if either state is not `Admissible`.
   - `nonphysical` if `Bn_T` or `face_speed_m_s` is not finite.
2. **Face frame.** Normal velocities are shifted by $-w$, and fields are scaled to $b=B/\sqrt{\mu_0}$. The result is a `FaceFrameProblem`.
3. **Solver.** `opt.solver->Solve(problem)` is called. An error it returns is passed on unchanged. Steps 3a–3c describe the two built-in solvers.

   3a. **Davis bounds** (both built-ins, helper `DavisBounds`).
   - $S_L=\min(u_L-c_{fL},\,u_R-c_{fR})$ and $S_R=\max(u_L+c_{fL},\,u_R+c_{fR})$ in the face frame.
   - `nonphysical` ("singular HLL fan (S_R <= S_L)") unless both are finite and $S_R>S_L$.

   3b. **HLL** (solver `"hll"`, helper `HllFaceFrameFlux`): the upwind physical flux if $S_L\ge0$ or $S_R\le0$; otherwise the HLL flux. The reported branch is `left_exterior`, `hll_fan` or `right_exterior`.
   3c. **HLLD** (solver `"hlld"`), following Miyoshi and Kusano (2005):
   - **Contact speed.**
     - With $A_K=\rho_K(S_K-u_K)$, the contact speed is $S_M = \dfrac{A_Ru_R - A_Lu_L - P_{tR}+P_{tL}}{A_R - A_L}$.
     - The two evaluations of $P_t^*$ must agree within $64\,\varepsilon\,\cdot$ (pressure scale); otherwise the fallback reason is `pressure_mismatch`.
     - Strict ordering $S_L<S_M<S_R$ is required; otherwise the reason is `unordered_waves`.
     - A vanishing $A_R-A_L$ gives `singular_contact`.
   - **Star states.**
     - With $D_K=A_K(S_K-S_M)-b_n^2$, a star state is degenerate when $|D_K|\le 64\,\varepsilon\,(|A_K(S_K-S_M)|+b_n^2)$.
     - In that case the analytic limit $v^*_t=v_t$, $b^*_t=b_t$ is used and `degenerate_limit = true`.
     - Otherwise $\rho^*_K=A_K/(S_K-S_M)$ and $b^*_t=b_t\,[A_K(S_K-u_K)-b_n^2]/D_K$ (MK05 eq. 45). The star velocity follows from the tangential-momentum jump condition with that computed field, $v^*_t=v_t+b_n(b_t-b^*_t)/A_K$. This equals MK05 eq. 44 in exact arithmetic, and it keeps the momentum condition satisfied to rounding as $D_K\to0$.
     - A non-positive star density or gas pressure gives `nonpositive_star`.
     - A non-finite intermediate gives `nonfinite`.
   - **Rotational speeds.** $S^*_K=S_M\mp|b_n|/\sqrt{\rho^*_K}$. They must satisfy $S_L\le S^*_L\le S_M\le S^*_R\le S_R$ within $o_{tol}=64\,\varepsilon\,(|S_L|+|S_R|+|S_M|)$; otherwise `unordered_waves`.
   - **$b_n = 0$ exactly.** The double-star states are skipped and the `zero_bn_*` branches are used.
   - **Fallback.** On any failure the HLL flux is returned, `fallback` records the reason, and `branch` is `hll_fan` or an exterior branch. **A fallback is not an error.**
4. **Answer check** (every solver): a non-finite flux gives `nonphysical` ("non-finite face flux"); non-finite or unordered wave speeds ($S_L>S_R$, or a non-finite $S_L$, $S_R$ or $S_M$) give `nonphysical`.
5. **Moving-face transform.** With face-frame flux $\mathbf F'$ and $b$ converted back to tesla, the returned inertial flux is:

   $$
   G_\rho=F'_\rho,\quad
   \mathbf G_m=\mathbf F'_m+w\,\hat n\,F'_\rho,\quad
   G_E=F'_E+wF'_{m_n}+\tfrac12w^2F'_\rho,\quad
   G_{B_t}=\sqrt{\mu_0}\,F'_{b_t}.
   $$

   This is exactly $\mathbf F(\mathbf U)-w\mathbf U$ for the inertial-frame state, which the face-kernel test checks.

Diagnostic speeds (`S_left`, `S_right`, `S_contact` and `max_signal_speed`) are **face-frame** values.

#### 4.3.3 `PhysicalFlux`

```cpp
FaceFlux PhysicalFlux(const Primitive& q, double Bn_T, double face_speed_m_s, double gamma, double mu0);
```

It returns the exact flux $\mathbf F(\mathbf U)-w\mathbf U$ of a single state, using the same transform. `branch` is set to `left_exterior`; the speed fields stay zero. It does not validate its input. It is used as the consistency oracle (equal states must reproduce it) and by tests.

#### 4.3.4 `SolveMovingWall`

```cpp
Result<FaceFlux> SolveMovingWall(const Primitive& interior, double Bn_T, double wall_speed_m_s,
                                 const SolverOptions& opt, double* discarded = nullptr);
```

It returns the flux through an impermeable wall moving at $w$, with the interior gas on the $+n$ side (the left end of a column):

1. **Invalid data.** If `interior` is not `Admissible`, or `Bn_T` or $w$ is not finite, it returns `nonphysical` ("inadmissible interior state, field or wall speed").
2. **Tangential states.** If any of `interior.v.y`, `v.z`, `B.y` or `B.z` is not exactly zero, it returns `unsupported` ("moving wall supports only vanishing tangential velocity and field"). A moving conducting wall with tangential field would need its own electric boundary condition.
3. **Mirror state.** The mirror state has normal velocity $2w-v_x$. `SolveFace(mirror, interior, Bn_T, w, opt)` is called, and its errors are returned unchanged.
4. **Face-frame recovery.** From the result it recovers $F'_{m_n}=G_{m_n}-wG_\rho$ and $F'_E=G_E-wF'_{m_n}-\tfrac12w^2G_\rho$.
5. **Wall pressure check.** The implied wall gas pressure is $p_w=F'_{m_n}+B_n^2/(2\mu_0)$. If $p_w\le0$, it returns `nonphysical` ("nonpositive approximate wall pressure (receding wall too fast for the mirror-state solver)"). This happens for a wall receding faster than the mirror-state fan can represent: HLL with Davis bounds gives $p-\rho|w|c_f$.
6. **Discarded round-off.** If `discarded` is non-null, it receives the dimensionless round-off that the exact wall conditions replace: $\max\!\big(|G_\rho|/(\rho s),\ |F'_E|/(e\,s)\big)$. Here $s$ is `max_signal_speed` and $e=\rho s^2/2+\gamma p/(\gamma-1)+B_n^2/\mu_0$. The column reports its maximum as `ColumnDiagnostics::max_wall_discard`.
7. **Exact wall flux.** It returns:
   - mass 0;
   - momentum $(F'_{m_n}, 0, 0)$;
   - energy $wF'_{m_n}$;
   - induction 0.

   Here $F'_{m_n}=p_w-B_n^2/(2\mu_0)$ is the wall normal stress.

The wall pressure is the selected solver's star pressure for the mirror problem. With HLL or HLLD and Davis bounds, the face-kernel test gives the closed form $p_0+\rho_0w(c_f+2w)$ for an advancing wall.

In the column, both `nonphysical` cases become `retry_step` (the step is halved); `unsupported` is returned at once.

#### 4.3.5 Face solvers: `amps_mhd/face_solver.hpp`

The owner's instruction of 18 December 2026 is that the Riemann solver must not be hard-wired. A solver is therefore an object:

```cpp
class FaceSolver {
 public:
  virtual ~FaceSolver() = default;
  virtual std::string Name() const = 0;          // registry key, e.g. "hlld"
  virtual std::string Description() const = 0;   // method, reference, substitutions
  virtual Result<FaceFrameFlux> Solve(const FaceFrameProblem& problem) const = 0;
};
using FaceSolverPtr = std::shared_ptr<const FaceSolver>;

struct FaceFrameState { double rho, u, v1, v2, p, b1, b2; };   // face rest frame; b = B/sqrt(mu0)
using FaceFrameVector = std::array<double, 7>;                 // rho, m_n, m_t1, m_t2, E, b_t1, b_t2
struct FaceFrameProblem { FaceFrameState minus, plus; double bn; double gamma; };
struct FaceFrameFlux {
  FaceFrameVector flux;                         // face-frame flux, Heaviside units
  double S_left, S_right, S_contact;            // face-frame speeds, m/s
  Branch branch = Branch::unclassified;
  FallbackReason fallback = FallbackReason::none;
  bool degenerate_limit = false;
};
```

**What a solver does and does not do.** A solver solves the Riemann problem of a **stationary** face in Heaviside units. The front end does everything else once, for every solver:

- input validation;
- the Galilean reduction to the face rest frame and back;
- SI field units;
- the moving-wall mirror state (`SolveMovingWall` works with any solver);
- the answer check.

**Contract of `Solve`.**

| Item | Requirement |
|---|---|
| Input | Guaranteed by the front end: both states admissible, `bn` finite, `gamma` finite and > 1. |
| `flux` | Finite. For equal states it must equal the exact physical flux to rounding (consistency). |
| `S_left`, `S_right` | Finite, `S_left <= S_right`: outer speeds that bound every wave of the solver's fan. $\max(\lvert S_L\rvert,\lvert S_R\rvert)$ is the face signal speed of the column's per-stage admissibility re-check (stage Courant number) and the wall round-off scale. The planned timestep comes from the states (§7), so these speeds must never underestimate the fan. |
| `S_contact` | Finite; 0 if the solver has no contact. |
| `branch` | The fan region supplying the flux, or `unclassified`. |
| `fallback` | `none`, or the reason a documented substitute flux was used. Never a silent substitution. |
| Errors | `nonphysical` when the solver has no admissible answer (the column halves and retries the step); `singular` for a vanished denominator without a documented limit. Never floor, clip or repair a state. |
| Threads | `Solve` is `const` and reentrant; no mutable state. |

**Helpers for solver authors** (exact physics, no approximation): `FaceFrameTotalPressure`, `FaceFrameEnergy`, `FaceFrameConserved`, `FaceFramePhysicalFlux`, `FaceFrameFastSpeed`, `DavisBounds` and `HllFaceFrameFlux`. A new HLL-family solver (HLLC, HLLE with other bounds, …) needs only its own intermediate states.

**Built-in solvers.** `BuiltinFaceSolvers()` returns `"hll"` and `"hlld"`, in that order, as shared instances; `DefaultFaceSolver()` returns `"hlld"`. Their code is in `src/solvers/hll.cpp` and `src/solvers/hlld.cpp`. It was moved there unchanged from the former `riemann.cpp`, and every formal row reproduces bit for bit (STATUS.md).

**Registry.**

```cpp
class FaceSolverRegistry {
 public:
  FaceSolverRegistry();                          // an isolated registry with the built-ins
  static FaceSolverRegistry& Global();           // process-wide, built-ins on first use
  Status Register(FaceSolverPtr solver);         // invalid_input: null, bad name, duplicate
  Result<FaceSolverPtr> Find(const std::string& name) const;   // invalid_input if unknown
  std::vector<std::string> Names() const;        // lexicographic
};
Result<FaceSolverPtr> FindFaceSolver(const std::string& name);   // Global().Find
bool IsValidFaceSolverName(const std::string& name);
```

- **Names.** 1–64 characters: a lower-case letter, then lower-case letters, digits, `_`, `-` or `.`.
- **No replacement.** A registered name is never silently replaced; a duplicate is refused.
- **Thread safety.** Every member function locks the registry.

**Where the name is used.**

- `PlanarConfig::solver` and `SolverOptions::solver` take the pointer, so an unregistered solver can be used directly.
- The `amhd-run` key `solver=` accepts every name registered when the schema is built, and the manifest records `solver=` and `solver_description=`.
- The test schemes are named `<solver><order>`, for example `hlld2`. Any registered solver works there, so the planar benchmark and piston programs accept a new solver with no code change.

**Adding a solver.**

1. Implement the class, for example in `src/solvers/<name>.cpp`, using the helpers above.
2. For a built-in solver, add its factory to `BuiltinFaceSolvers()` (`src/face_solver.cpp`) and the source to the `amhd_solver` target. For an application-specific solver, call `FaceSolverRegistry::Global().Register(...)` at start-up, before any deck is parsed.
3. `tests/test_solver_registry.cpp` applies the generic contract to **every** registered solver:
   - consistency against an independent SI flux;
   - mirror symmetry;
   - bitwise uniform-state preservation in the column, orders 1 and 2;
   - a magnetized shock tube that must advance without error and close the ledger to $3\times10^{-12}$.

   A new built-in solver is exercised as soon as it is registered. Its own closed forms and branch logic need a specific test, as `test_face_kernel.cpp` and `test_degeneracy.cpp` provide for HLL and HLLD.
4. Record the decision in `DECISIONS.md` ([Section 8.1](#81-authority-first)). A new solver is a changed method: it is not a release candidate until a versioned decision and a fresh qualification run say so (§10 disposition).

The test registers a Rusanov solver, `test.rusanov`, written outside the library as a worked example, and checks it on moving faces against an SI formula derived independently.

#### 4.3.6 Stage-flux corrections: `amps_mhd/flux_correction.hpp`

A stage-flux correction is an optional, named plug-in that may change the face fluxes of one grid line after the face solver has produced them and before the conservative difference is taken. **The default is none**, and the update is then the uncorrected scheme bit for bit.

**Why it is not a face solver.** A `FaceSolver` sees the two states at one face. A correction sees the whole line, because the defect it removes is a property of a group of neighbouring cells.

```cpp
using LineVector = std::array<double, kComponents>;   // order of components.hpp

struct FluxLine {                 // one grid line at one stage (read-only)
  const Primitive* cells;         // n cell-average primitives, laboratory frame (B.x ignored)
  int n;
  double Bn_T;                    // uniform normal field
  double face_speed_m_s;          // speed of every face
  double gamma, mu0;
};

class FluxCorrection {
 public:
  virtual std::string Name() const = 0;          // registry key
  virtual std::string Description() const = 0;   // one line
  // flux[0..n]: relative fluxes of laboratory-frame quantities (what SolveFace returns).
  // Faces 1..n-1 may be changed in place; faces 0 and n must not.
  virtual Status Apply(const FluxLine& line, LineVector* flux, FluxCorrectionStats* stats) const = 0;
};
using FluxCorrectionPtr = std::shared_ptr<const FluxCorrection>;
```

**Contract of every correction.**

| Requirement | Meaning | Enforced by |
|---|---|---|
| Conservative | Only face fluxes change; each interior face keeps one flux shared by its two cells. | flux form; `correction.conservation_closure` |
| End faces untouched | Faces 0 and `n` are never modified, so boundary receipts and wall work are unchanged. | the column refuses a violation (`invalid_input`); `correction.end_faces_untouched` |
| Frame independent | Covariant under a Galilean boost along the line and under $x\to-x$. | `correction.galilean_column`, `correction.mirror_symmetry` |
| Inactive means bitwise inactive | An uncorrected face keeps the solver's flux bit for bit. | `correction.inactive_*`, `correction.refuses_non_shock_layers` |
| Stateless | `Apply` is `const` and thread safe; no memory between calls. | interface |
| No floors, no smoothing | The state is never altered, only fluxes. | interface |

**Registry.** `FluxCorrectionRegistry` works like the solver registry: `Global()`, `Register`, `Find`, `Names`, and the free function `FindFluxCorrection(name)`.

- The reserved name `none` returns the null pointer (no correction). It cannot be registered.
- Names follow the solver key rule. A registered name is never replaced.

**Where the name is used.**

- `PlanarConfig::flux_correction` takes the pointer (null by default).
- The `amhd-run` key `flux_correction=` accepts `none` and every registered name; the manifest records the name, the description and the counters.
- Test scheme names take an optional suffix: `<solver><order>+<correction>`, for example `hlld2+shock-layer`.

##### The built-in `shock-layer` correction

**Defect removed.** Inside a captured shock the cells hold mixtures $\mathbf U(\theta)=\mathbf U_d+\theta(\mathbf U_u-\mathbf U_d)$ of the downstream and upstream states. When these obey the jump conditions $\mathbf F_u-\mathbf F_d=s(\mathbf U_u-\mathbf U_d)$, the exact time-averaged flux through a face crossed by the shock lies on the line

$$\mathbf F=\mathbf F_d+g\,(\mathbf F_u-\mathbf F_d),\qquad 0\le g\le1 .$$

The flux of a mixed state does not, because $\mathbf F$ is nonlinear. The off-line part is left behind the shock. It is the start-up entropy wave that fails the frozen §10 local gate (`REPAIR_INVESTIGATION.md`).

**Premise and scope.** The correction is valid only where that picture holds: two locally uniform states joined by a compact layer.

- It acts on a shock that is compact when first seen, such as a discontinuity in the initial data, and keeps it compact.
- It does **not** convert a shock that already has the base scheme's profile with its oscillation train, a shock still forming from a smooth compression, or a shock next to another feature or a line end. Converting a developed profile releases the difference between the two discrete profiles as a pulse of the size of the original defect.

**Algorithm, each stage.**

1. **Seeds.** A face is a seed if the normal velocity drops across it by more than `seed_compression` times the mean fast speed of its two cells. With no seed nothing else is evaluated.
2. **Peak.** The jump of a face is a sum of primitive differences in units of the largest density, pressure and fast speed within `neighbourhood_faces`. A seed is a peak if its jump exceeds that of every other face within $2h+1$ faces, where $h$ is `half_width_faces`. Adjacent faces with exactly equal jump form one peak. A seed on the flank of a larger feature is not a peak.
3. **Compactness.** $X$ is the jump outside the stencil divided by the jump inside it. The outside part is summed over the neighbourhood with a window that is flat to half its reach and then falls linearly to zero.
4. **Layer.** The stencil: the peak and $h$ faces on either side (five faces by default).
5. **End states.** The cells `pad_cells` beyond the two ends of the layer. A layer without room for them, next to a line end, is left alone.
6. **Layer frame.** All norms are taken in the frame moving with the mean normal velocity of the end states, in units of their mean density and largest fast speed.
7. **Jump conditions.** $s$ is the least-squares solution of $\Delta\mathbf F=s\,\Delta\mathbf U$. The residual is $|\Delta\mathbf F-s\,\Delta\mathbf U|/(c_0|\Delta\mathbf U|)$.
8. **Wave family.** The Lax conditions select a fast shock, its direction and its downstream end. Slow and intermediate shocks, contacts and rotations are left to the base scheme.
9. **Measuring covector.** $\boldsymbol\ell$ is the analytic left eigenvector of the fast family that runs into the shock from behind, at the downstream end state. The layer coordinate is $g=\boldsymbol\ell\cdot(\mathbf F-\mathbf F_d)/\boldsymbol\ell\cdot(\mathbf F_u-\mathbf F_d)$. This choice makes the downstream end compressive, so no tail is left behind.
10. **Correction.** $\mathbf F\leftarrow\mathbf F+\sigma\,[\mathbf F_d+g(\mathbf F_u-\mathbf F_d)-\mathbf F]$ at every face of the layer.

**The weight $\sigma$** is the product of four continuous factors. There is no on/off switch: each change of weight releases a pulse.

| Factor | 1 when | 0 when | Parameters (frozen defaults) |
|---|---|---|---|
| Compactness | $X\le$ `outside_full` | $X\ge$ `outside_zero` (logarithmic in between) | 0.03, 0.07 |
| Residual | residual ≤ `residual_full` | residual ≥ `residual_zero` (logarithmic in between) | 0.01, 0.1 |
| Strength | largest face compression ≥ 2 × seed | ≤ seed | `seed_compression` 0.05 |
| Motion | shock speed relative to the faces ≥ 2 × minimum | ≤ minimum | `min_grid_speed` 0.01 (fast speeds) |

The remaining defaults are `half_width_faces` 2, `pad_cells` 2 and `neighbourhood_faces` 16.

**Where the compactness window comes from** (MC + HLLD, measured; `REPAIR_INVESTIGATION.md` §4.E):

| Shock | $X$ |
|---|---|
| Corrected shock, every sub-cell position, 400 to 6,400 cells | ≤ 0.015 |
| Base-scheme shock moving fast through the grid (frozen step cases) | ≤ 0.021 once the start-up wave has left; up to 0.096 before |
| Base-scheme shock moving slowly through the grid (pistons), developed | 0.13 to 0.17 |
| Compression still steepening into a shock | 1.7 falling to 0.2 |

**Parameters.** The built-in instance uses the frozen defaults of `ShockLayerParameters`. `MakeShockLayerCorrection(name, parameters)` creates a variant under another name, for parameter studies or other applications; registering it is the caller's choice. The names `none` and `shock-layer` are refused there.

**Counters** (`FluxCorrectionStats`, in `ColumnDiagnostics::correction`): calls, seed faces, peaks found (`layers_found`), layers and faces corrected, layers declined by reason (`rejected_length`: not compact; `rejected_at_line_end`; jump conditions; wave family; weak; slow in the grid; degenerate), the largest weight and residual, and the longest corrected layer.

**Limits of the built-in correction.**

- It treats fast shocks only.
- It does not engage on a shock formed from a smooth compression, or on a shock born at a wall. On the two frozen pistons the corrected scheme is therefore the base scheme: bit for bit on the smooth piston, and nearly so on the sudden piston.
- A shock that is nearly stationary relative to the faces is left to the base scheme.
- Two events are discrete and rare: a layer gaining room at a line end, and a weaker shock losing its peak to a stronger one within $2h+1$ faces.
- Verified on isolated plane fast shocks only. A fast shock separating from other waves in a general Riemann problem is converted once it is isolated, if the base profile is compact there; that case is not qualified.
- The corrected shock is three to four faces wide, so its L1 error depends on its position inside a cell. Under the frozen single-time convergence-ratio gate this fails two bounded rows (`STATUS.md`).
- It is a changed method. It is not a release candidate without a versioned decision and a fresh qualification run (§10 disposition). By DECISIONS item 19 it stays experimental: its rows are in the `qualification` group and carry no release vote. Before it is reconsidered it needs tests it was not tuned on, with its parameters frozen.

**Closed-form pieces** (namespace `ShockLayer`, public for the tests): `ConservedDensities`, `RelativeFlux`, `FastLeftEigenvector` and `ToFrame` (the Galilean map of a flux).

**Adding a correction.** Implement `FluxCorrection`, register it with `FluxCorrectionRegistry::Global().Register(...)` before any deck is parsed, and give it tests for every row of the contract table. `tests/test_flux_correction.cpp` is the model, including the negative controls.

### 4.4 `amps_mhd/planar_column.hpp`: the planar finite-volume column

#### 4.4.1 Enumerations and helpers

```cpp
enum class Reconstruction : std::uint8_t { constant = 0, mc = 1 };      // ReconstructionName(): "constant" | "mc"
enum class Integrator     : std::uint8_t { euler = 0, ssprk2 = 1 };     // IntegratorName():     "euler" | "ssprk2"
enum class TimestepRule   : std::uint8_t { cellwise = 0, global = 1 };  // TimestepRuleName():   "cellwise" | "global"
constexpr int kComponents = 7;
enum Component : int { kMass = 0, kMomX = 1, kMomY = 2, kMomZ = 3, kBy = 4, kBz = 5, kEnergy = 6 };
const char* ComponentName(int c);   // "mass" "momentum_x" "momentum_y" "momentum_z" "B_y" "B_z" "energy"

std::array<double, kComponents> CellIntegrals(const Primitive& q, double Bx, double dx,
                                              double gamma, double mu0);
```

`CellIntegrals` returns the per-area integrals of a uniform state over a cell of width `dx`. It sets `q.B.x = Bx` before computing the energy.

#### 4.4.2 Boundaries and motion

```cpp
struct PlanarBoundary {
  enum class Kind : std::uint8_t { exterior = 0, moving_wall = 1 } kind = Kind::exterior;
  Primitive exterior;       // used when kind == exterior (lab frame)
};

struct GridMotion {
  std::function<double(double)> speed;          // w(t), m/s
  std::function<double(double)> displacement;   // x_left(t) - x_left(0), m
  bool moving() const { return static_cast<bool>(speed); }
};
```

- **`exterior`.** A fixed laboratory primitive state fills both ghost cells. At `Create` the state goes through the same integral round trip as a cell (`CellIntegrals`, then `ToPrimitive`). This keeps uniform states bitwise invariant and makes undisturbed far-face receipts exact (DECISIONS item 4).
- **`moving_wall`.** Allowed on the **left** end only. The wall moves with the grid speed $w(t)$; its flux comes from `SolveMovingWall`. Mirror ghosts are used only to limit the slope of cell 0. The cells next to the wall must have zero tangential velocity and field. Otherwise the stage fails with `unsupported`, which is not retried.
- **Right end.** It must be `exterior`; anything else gives `unsupported` at `Create`.
- **Motion.** If `motion.moving()`, all faces translate with `speed(t)`, evaluated at each stage time. `displacement(t)` is used only for positions (`left_position_m()`, `cell_center_m()`). The column does not check that `displacement` is the integral of `speed`; that consistency is the caller's responsibility. The piston pack supplies both in closed form.

#### 4.4.3 `PlanarConfig`

| Field | Type | Default | Meaning and constraints (checked by `Create`) |
|---|---|---|---|
| `cells` | `int` | 0 | Number of cells, at least 1. |
| `length_m` | `double` | 0 | Domain length, finite and > 0. $\Delta x=$ `length_m/cells`. |
| `origin_m` | `double` | 0 | Lab position of the left end at $t=0$; finite. |
| `gamma` | `double` | 5/3 | Finite and > 1. |
| `mu0` | `double` | `kMu0` | Finite and > 0. |
| `Bx_T` | `double` | 0 | Uniform normal field, finite. |
| `solver` | `FaceSolverPtr` | built-in `"hlld"` | Face solver object; must not be null (`invalid_input`). Any `FaceSolver`, registered or not ([Section 4.3.5](#435-face-solvers-amps_mhdface_solverhpp)). |
| `flux_correction` | `FluxCorrectionPtr` | null (none) | Optional stage-flux correction ([Section 4.3.6](#436-stage-flux-corrections-amps_mhdflux_correctionhpp)). Null leaves the scheme unchanged bit for bit. |
| `reconstruction` | `Reconstruction` | `mc` | `constant` (first order) or MC-limited primitives. |
| `integrator` | `Integrator` | `ssprk2` | `euler` (historical comparison only) or SSP-RK2. |
| `timestep` | `TimestepRule` | `cellwise` | See [Section 4.4.6](#446-timestep-rules). |
| `cfl` | `double` | 0.35 | In $(0,1]$, and no larger than the stage limit: 1 for `constant`, 0.5 for `mc`. |
| `max_halvings` | `int` | 8 | In $[0,60]$. Up to `max_halvings+1` attempts per step. |
| `left`, `right` | `PlanarBoundary` | exterior with a zero state | Exterior states must be `Admissible`. `right` must be exterior. |
| `motion` | `GridMotion` | static | `speed` and `displacement` must be given together. `displacement(0.0)` must be exactly 0. A left `moving_wall` requires motion. |
| `knots_s` | `std::vector<double>` | empty | Times at which the integrator lands exactly. Each must be finite and > 0, and the list strictly increasing (`Create` does not sort it). |
| `attempt_log_min_steps` | `int` | 0 | Attempt log: see [Section 4.4.8](#448-diagnostics-and-the-attempt-log). |
| `attempt_log_min_time_s` | `double` | 0 | Attempt log: see [Section 4.4.8](#448-diagnostics-and-the-attempt-log). |
| `stage_fault` | `std::function<bool(int stage, double t)>` | null | **Test-fixture hook only.** It is called once per stage evaluation. Returning `true` makes the stage fail with `retry_step` ("injected fault (test fixture)"). It cannot change any physical value. It is null in every production use (E4, DECISIONS item 11). |

#### 4.4.4 Cells, creation and accessors

```cpp
struct PlanarCells { std::array<std::vector<double>, kComponents> q; int size() const; };

class PlanarColumn {
 public:
  static Result<PlanarColumn> Create(const PlanarConfig& config, PlanarCells initial);
  Status AdvanceTo(double t_end_s, const StepObserver& observer = nullptr);
  double time() const;                 // s, starts at 0
  double dx() const;                   // m
  const PlanarConfig& config() const;
  const PlanarCells& cells() const;    // current cell integrals per unit area
  const ColumnDiagnostics& diagnostics() const;
  const std::array<LedgerRow, kComponents>& ledger() const;
  double wall_work_J_m2() const;       // time-integrated wall energy flux, J/m2
  double left_position_m() const;      // origin_m + displacement(time) (or origin_m if static)
  double cell_center_m(int i) const;   // left_position_m() + (i + 0.5) dx (lab frame)
  Result<Primitive> primitive(int i) const;   // cell-average primitive (B.x = Bx_T)
};
using StepObserver = std::function<void(const PlanarColumn&)>;
```

`PlanarCells::q[k][i]` holds the integral of component `k` over cell `i` per unit area. `B_x` is not stored.

`Create` checks, in this order:

1. `cells`;
2. `length_m`;
3. `origin_m`;
4. `gamma`;
5. `mu0`;
6. `Bx_T`;
7. `cfl` range;
8. `cfl` against the stage limit ("cfl exceeds the forward-Euler admissibility limit of the reconstruction");
9. `max_halvings`;
10. right boundary kind (`unsupported`);
11. wall without motion;
12. motion completeness;
13. exterior admissibility;
14. knots;
15. `displacement(0)`;
16. component vector sizes;
17. exterior ghost round trip;
18. validation of every initial cell. A failure here is reported as `invalid_input` with the cell `index`.

Every failure is `invalid_input`, except the right-boundary check, which is `unsupported`. On success the ledger's initial inventories are set and `time() == 0`.

`primitive(i)` returns `invalid_input` for an index out of range. Otherwise it returns the `ToPrimitive` result of the cell average.

`AdvanceTo(t_end_s, observer)` advances to exactly `t_end_s`; see [Section 4.4.7](#447-step-control-rejection-and-landing). It returns `invalid_input` if `t_end_s` is not finite or not later than `time()`. If given, the observer is called after **every accepted step** with the column in its committed state. It must not modify the column.

#### 4.4.5 Spatial operator

Each stage evaluates $L(\mathbf U,t)$ in four steps, with one optional step between the third and fourth:

1. **Cell-average primitives.** A failure of `ToPrimitive` in a cell gives `retry_step` with that cell index and the stage.
2. **Reconstruction.**
   - `constant`: both face values equal the cell average.
   - `mc`: the MC limiter is applied per primitive variable ($\rho, p, v_x, v_y, v_z, B_y, B_z$):

     $$s=\operatorname{sgn}\cdot\min(2|\Delta_-|,\,2|\Delta_+|,\,\tfrac12|\Delta_-+\Delta_+|)$$

     with $s=0$ if $\Delta_-\Delta_+\le0$. The face values are $q\mp s/2$.
   - If either face value of a cell is not `Admissible`, both are reset to the cell average for this stage, and `slope_reductions` is incremented once for that cell. No floor is ever applied.
3. **Face fluxes.**
   - All $N+1$ faces move with $w(t)$. Ghost states are the exterior states (two layers) or, at a wall, mirror images of cells 0 and 1.
   - Each face calls `SolveFace`, or `SolveMovingWall` at a left wall.
   - A `nonphysical` error from the kernel becomes `retry_step` with the face index and stage. Other codes pass through unchanged; for example, the wall's `unsupported` is not retried.
3b. **Stage-flux correction** (only if `flux_correction` is set).
   - The correction receives the cell-average primitives of the physical cells and the face fluxes, and may change interior faces.
   - The column checks the result: a changed end face gives `invalid_input`; a non-finite flux gives `retry_step`. A `nonphysical` error from the correction becomes `retry_step`.
4. **Stage Courant recheck.**
   - The stage Courant number is $C=\max_i \Delta t\,(\alpha_{i-1/2}+\alpha_{i+1/2})/(2\Delta x)$, where $\alpha_f$ is `max_signal_speed` of the actual face solution.
   - The limit is 1 for `constant` and 0.5 for `mc`, the forward-Euler admissibility limits (DECISIONS item 1).
   - $C$ above the limit (or NaN) gives `retry_step` ("stage Courant number exceeds the admissibility limit").

The update rate of cell $i$ is $G_{i-1/2}-G_{i+1/2}$.

#### 4.4.6 Timestep rules

The step is planned from the **accepted** cell averages at the start of the step, with $w=w(t^n)$:

- **`cellwise`** (§7):
  - $\Delta t = \mathrm{CFL}\cdot\min_i\, 2\Delta x/(\alpha_{i-1/2}+\alpha_{i+1/2})$.
  - $\alpha_f=\max(|S_L|,|S_R|)$ is the Davis bound of the two cell averages next to face $f$, in the face frame. The exterior ghost, or the wall mirror state, is used at the ends.
  - `singular` ("no finite signal speed") if no finite positive bound exists.
- **`global`** (historical fixture):
  - $\Delta t = \Delta x\cdot(\mathrm{CFL}/\max)$, where the maximum of $\max(-(v_x-w-c_f),\,v_x-w+c_f)$ is taken over all cells and the exterior ghost states.
  - `singular` ("zero signal speed") if the maximum is not positive and finite.

Either rule returns `nonphysical` if $w(t)$ is not finite. A planning error is returned immediately, with no retry.

#### 4.4.7 Step control, rejection and landing

For each step:

1. **Landing point.** It is the earlier of `t_end_s` and the first knot after `time()`. If the planned $\Delta t$ reaches it, $\Delta t$ is cut to land there exactly; on acceptance, `time()` is set to the landing value itself, not to `time()+dt`.
2. **Attempt.**
   - **SSP-RK2:**
     - $\mathbf Y=\mathbf U^n+\Delta t\,L(\mathbf U^n,t^n)$; validate $\mathbf Y$.
     - $\mathbf U^{n+1}=\tfrac12[\mathbf U^n+\mathbf Y+\Delta t\,L(\mathbf Y,t^n+\Delta t)]$; validate $\mathbf U^{n+1}$.
     - Boundary data, including the wall speed, are evaluated at each stage's own time.
   - **Euler:** one stage.
   - Validation of a stage converts every cell to primitives. Failure gives `retry_step`.
3. **Rejection.**
   - If the attempt fails with `retry_step`, the candidate is discarded, `rejected_attempts` is incremented, `last_rejection` is set, $\Delta t$ is halved and the step is retried without landing.
   - At most `max_halvings + 1` attempts are made. After that, `AdvanceTo` returns `exhausted` ("step rejected after the maximum number of halvings; last: <last rejection>").
   - Any other error code is returned at once.
   - In every error case **the accepted state, time, ledger and wall work are unchanged**. The column can be inspected and `AdvanceTo` can be called again.
4. **Time resolution.** If $\Delta t\le0$ or `time()+dt == time()`, `AdvanceTo` returns `singular` ("timestep below the time resolution").
5. **Commit.**
   - The candidate is swapped in, and boundary receipts and wall work are added with the integrator's stage weights: ½ and ½ for SSP-RK2, 1 for Euler.
   - `last_dt_s`, `accepted_steps` and `min_internal_energy_fraction` are updated, the ledger is recomputed, and the observer is called.

Every error returned from `AdvanceTo` has `epoch` set to the number of accepted steps.

#### 4.4.8 Diagnostics and the attempt log

```cpp
struct ColumnDiagnostics {
  std::uint64_t accepted_steps, rejected_attempts, face_solves, solver_fallbacks;
  std::array<std::uint64_t, kFallbackReasonCount> fallback_by_reason;   // indexed by FallbackReason
  std::int64_t first_fallback_face = -1;  double first_fallback_time_s = -1.0;
  std::uint64_t degenerate_limit_faces, slope_reductions;
  std::array<std::uint64_t, kBranchCount> branch_counts;   // indexed by Branch
  double min_internal_energy_fraction = 1.0;         // min over cells of (p/(gamma-1))/E
  double max_wall_discard = 0.0;                     // max of SolveMovingWall's `discarded`
  double last_dt_s = 0.0;
  std::string last_rejection;                        // Describe() of the last rejection
  FluxCorrectionStats correction;                    // stage-flux correction counters (all 0 without one)
  std::vector<AttemptRecord> attempts;               // start-up attempt log
};

struct AttemptRecord {
  double t_s, dt_s; bool accepted;
  double stage_courant[2];                 // stage Courant numbers (0 if the stage did not run)
  std::uint64_t fallbacks, slope_reductions;   // during this attempt
  std::string reason;                      // rejection reason, empty if accepted
};
```

The counters `face_solves`, `solver_fallbacks` (documented substitutions such as HLLD→HLL), `fallback_by_reason`, `degenerate_limit_faces`, `slope_reductions` and `branch_counts` count **every** stage evaluation, including stages of rejected attempts.

`min_internal_energy_fraction` covers the initial state and the final validated state of each accepted step.

An attempt (accepted or rejected) is appended to `attempts` while `accepted_steps < attempt_log_min_steps` **or** `time() < attempt_log_min_time_s`. This is the §10A start-up record.

#### 4.4.9 Ledger

```cpp
struct LedgerRow {
  double initial, initial_abs;     // domain integral and sum |cell| at t = 0
  double current, current_abs;     // now (compensated sum)
  double inflow;                   // left_receipt - right_receipt
  double left_receipt;             // time-integrated flux through the left face (+x)
  double right_receipt;            // time-integrated flux through the right face (+x)
  double residual() const;         // current - initial - inflow
  double closure_relative() const; // |residual| / (initial_abs + current_abs + |inflow|), 0 if scale 0
};
```

All sums use `CompensatedSum`. The units are those of the cell integrals: per unit area, time-integrated.

For a moving wall:

- the mass `left_receipt` is exactly 0;
- the energy `left_receipt` equals `wall_work_J_m2()`, the piston work $\int w\,[p_w-B_n^2/(2\mu_0)]\,\mathrm dt$.

The closure normalization is the frozen §10 fixture's operand scale.

### 4.5 `amps_mhd/problems/planar.hpp`: the planar pack

Namespace `AMPS::MHD::Planar`; target `amhd_problems`.

#### `struct Units`

See [Section 3.6](#36-the-10-normalization). Members:

- `d_kg_m3 = 1e-17`, `u_m_s = 1e6`, `length_m = 1e9`, `mu0 = kMu0`;
- `p_Pa()` and `B_T()`;
- `component_scale()`, which returns $(d,du,du,du,B_*,B_*,p_*)$;
- `Scaled(rho, p, vx, vy, vz, by, bz)`, which returns an SI `Primitive` from values in §10 units, with `B.x = 0`.

#### Step problem (§10)

```cpp
struct StepProblem {
  Primitive left, right;        // lab-frame states; B.x ignored
  double Bx_T = 0.0;            // uniform normal field
  double x0_m = 0.0;            // initial jump position, measured from the left end
  double length_m = 0.0;
  double exact_speed_m_s = 0.0; // exact jump speed V (scoring only)
};
PlanarCells  StepCells (const StepProblem& p, double xj_m, int cells, double gamma, double mu0);
PlanarConfig StepConfig(const StepProblem& p, int cells, double gamma, double mu0);
```

- **`StepCells`** places a jump at `xj_m`, measured from the left end. Cell $i$ receives the fraction $f=\mathrm{clamp}(x_j/\Delta x-i,\,0,\,1)$ of the left state's integrals and $1-f$ of the right state's. A face-aligned jump therefore gives pure cells, and a subcell jump gives one exact cut cell. Pass `p.x0_m` for the standard initial condition. The function does not read `x0_m` itself.
- **`StepConfig`** sets `cells`, `length_m`, `gamma`, `mu0` and `Bx_T`, and puts exterior boundaries on both ends with `B.x = Bx_T`. Everything else keeps its `PlanarConfig` default: HLLD, MC, SSP-RK2, cellwise, CFL 0.35, no motion and no knots.

#### Piston problem (§§9.1–9.3)

```cpp
struct PistonProblem {
  double rho1_kg_m3 = 1e-17;  double U_m_s = 1.4e6;  double a1_m_s = 1.4e6;
  double Bn_T = 0.0;          double ramp_s = 0.0;   double length_m = 2e9;
  double gamma = 5.0 / 3.0;
  double p1_Pa() const;               // rho1 a1^2 / gamma
  Primitive ambient() const;          // rest, p1, B = (Bn, 0, 0)
  double speed(double t_s) const;     // w(t)
  double displacement(double t_s) const;   // x_w(t)
};
PlanarCells  PistonCells (const PistonProblem& p, int cells, double mu0);
PlanarConfig PistonConfig(const PistonProblem& p, int cells, double mu0);
```

Kinematics, with $T_r$ = `ramp_s`:

- **Sudden start** ($T_r\le0$):
  - `speed(t) = U` for every $t$, including $t\le0$, so the first stage at $t=0$ already sees the moving wall;
  - `displacement(t) = U t` for $t>0$ and 0 for $t\le0$.
- **Ramp** ($T_r>0$):
  - `speed(t)` is 0 for $t\le0$, $U\sin^2(\pi t/(2T_r))$ for $0<t<T_r$, and $U$ for $t\ge T_r$;
  - `displacement(t)` is $U[t/2-T_r\sin(\pi t/T_r)/(2\pi)]$ for $0<t<T_r$ and $U(t-T_r/2)$ for $t\ge T_r$.

`PistonCells` fills every cell with the uniform ambient state (using `p.gamma`).

`PistonConfig` sets:

- `cells`, `length_m`, `origin_m = 0`, `gamma = p.gamma`, `mu0` and `Bx_T = Bn_T`;
- a left `moving_wall` and a right `exterior` boundary with the ambient state;
- `motion` from `speed`/`displacement` (on a copy of `p`);
- a knot at `ramp_s` if it is > 0.

Any further knots you add must keep the list strictly increasing.

#### Allowlist

```cpp
const std::vector<std::string>& AllowedProblems();   // {"planar-step", "planar-piston"}
Status CheckAllowed(const std::string& problem);
```

`CheckAllowed` returns `unsupported` for any other name: "problem 'X' is not in the part-1 allowlist (planar pack only; other packs await the owner's part-2 decision)". `amhd-run` calls it before parsing a deck.

### 4.6 `amps_mhd/analysis/planar_metrics.hpp`: scoring

Namespace `AMPS::MHD::Analysis`; target `amhd_analysis`. These functions only read a column; they never modify it.

#### `ScoreStep` (§10)

```cpp
Result<StepScore> ScoreStep(const PlanarColumn& column, const Planar::StepProblem& problem,
                            const Planar::Units& units, double exclusion_m);
```

**Precondition:** a static grid. A column with `motion` is refused with `unsupported`, because the frozen score is defined on the fixed grid only. Positions are lab positions: the cell center is $x_0+(i+\tfrac12)\Delta x$ with $x_0=$ `origin_m`, and the exact jump is at $x_j=$ `x0_m + exact_speed_m_s * time()`. With `origin_m = 0`, which is what the frozen fixture uses, these reduce bitwise to $(i+\tfrac12)\Delta x$ and $x_j/\Delta x-i$. It computes, at the column's current time:

- **`profile_l1`.** For each cell and component, the exact average is $f\,U_L+(1-f)\,U_R$ with $f=\mathrm{clamp}((x_j-x_0)/\Delta x-i,0,1)$. This is the exact integral of the translated step, including the cut cell. Then $\sum_{i,k}|U^{num}_{ik}-U^{ex}_{ik}|/\mathrm{scale}_k\cdot\Delta x/L$, where $L$ is the column length.
- **`local_max` with location fields.** The maximum scaled error over components and over cells whose center satisfies $|x_c-x_j|>$ `exclusion_m` (strictly). The location fields are `local_cell`, `local_component`, `local_x_m` (the lab center), `local_signed` and `local_side` (`"left"` if $x_c<x_j$, else `"right"`). The maxima per side are `local_max_left` and `local_max_right`.
- **`contact_pressure_defect`.** $\max_i|p_i-p_R|/p_*$ over all cells. It is meaningful for the contact case, where $p_L=p_R$.
- **`midpoint_cells` and `midpoint_crossings`.**
  - The threshold is $(\rho_L+\rho_R)/2$.
  - Consecutive cell-average densities are scanned from left to right. The scan starts from $\rho_L$ at a virtual center $x_0-\Delta x/2$.
  - Every crossing in the direction of the jump is counted. The first crossing is located by linear interpolation between the two centers.
  - `midpoint_cells` $=|x_{mid}-x_j|/\Delta x$. It is $+\infty$ only if there is no crossing (`midpoint_crossings == 0`).
- **`conservation_residual`.** $\max_k$ `ledger()[k].closure_relative()`.
- **`boundary_error`.** $\max_k |\mathrm{inflow}_k - V t\,(U_{L,k}-U_{R,k})|/(L\cdot\mathrm{scale}_k)$. It compares the far-face receipts with the exact receipts of a step that translates at $V$.

It fails if the grid moves (`unsupported`) or if a cell's primitive recovery fails (that error).

```cpp
std::vector<ProfileRow> StepErrorProfile(const PlanarColumn&, const Planar::StepProblem&, const Planar::Units&);
struct ProfileRow { double x_m; std::array<double, kComponents> signed_error; };
```

It returns signed scaled errors for every cell. `x_m` is the lab center, `cell_center_m(i)`.

#### Pistons (§9.2)

```cpp
struct SuddenExact { double shock_speed_m_s; double rho2, p2; };   // supplied by the oracle
std::vector<std::array<double, kComponents>>
SuddenExactCells(const PlanarColumn&, const Planar::PistonProblem&, const SuddenExact&);
Result<WallHeating> ScoreWallHeating(const PlanarColumn&, const Planar::PistonProblem&,
                                     const SuddenExact&, const Planar::Units&,
                                     double exclusion_m, std::vector<WallHeatingRow>* rows);
```

- **`SuddenExactCells`** returns the exact per-volume averages on the column's current translated cells. The cell left edge is $a=x_w+i\Delta x$, and the shock is at $x_s=V_s t$. The downstream fraction is $\mathrm{clamp}((x_s-a)/\Delta x,0,1)$. The downstream state is $(\rho_2,p_2,v=U,B=(B_n,0,0))$, and the upstream state is ambient.
- **`ScoreWallHeating`** is the §9.2 wall-heating diagnostic. It scores every cell whose lab center is more than `exclusion_m` from $x_s$, **including the wall cell**. It fills:
  - `local_max` and its location, given as `local_distance_from_wall_m`;
  - `integrated_abs` $=\sum|err|\,\Delta x/L$;
  - the signed values of cell 0: `wall_density_rel`, `wall_pressure_rel`, `wall_entropy_proxy` $=\ln[(p/p_2)(\rho_2/\rho)^\gamma]$ and `wall_velocity_rel`.

  If `rows` is non-null, it receives one `WallHeatingRow` per cell with center $< x_s+$ `exclusion_m` (downstream and band). Each row holds the distance from the wall, the four relative values and seven scaled conserved errors. The function fails only on a primitive-recovery error.

#### `RemapConservative` (§9.3 item 2)

```cpp
Result<std::vector<double>> RemapConservative(const std::vector<double>& ref_edges,     // n+1, increasing
                                              const std::vector<double>& ref_integrals, // n, per area
                                              const std::vector<double>& cand_edges,    // m+1, increasing
                                              double outside,                           // per-volume value
                                              int order);                               // 0 or 1
```

It returns the integral of the reference over each candidate cell (m values), integrating the reference reconstruction exactly:

- `order == 1`: minmod-limited piecewise-linear, with zero slope in the first and last reference cells;
- `order == 0`: piecewise constant.

Parts of a candidate cell outside the reference support use `outside`. The caller must justify that value; the §9.3 tests use the ambient state, backed by the reference's causal-buffer check.

The difference between orders 0 and 1 is the remap uncertainty (DECISIONS item 7). It returns `invalid_input` for: no reference cell, `ref_edges.size() != ref_integrals.size() + 1`, fewer than two candidate edges, non-finite or non-increasing edges, a non-finite `outside`, or an order other than 0 or 1.

### 4.7 `amps_mhd/analysis/characteristics.hpp`: characteristic projection

A diagnostic for the §10 "project outgoing perturbations onto local characteristic families" step.

```cpp
struct CharacteristicProjection {
  bool regular = false;  std::string reason;
  std::array<double, 7> speed_m_s{};    // eigenvalues, lab frame
  std::array<double, 7> amplitude{};    // dW = sum_k a_k r_k (scaled units)
  double min_gap = 0.0;                 // min |lambda_i - lambda_j| / c_f
};
const char* FamilyName(int k);  // 0 fast-, 1 alfven-, 2 slow-, 3 entropy, 4 slow+, 5 alfven+, 6 fast+
CharacteristicProjection ProjectCharacteristics(const Primitive& reference, const Primitive& perturbed,
                                                double Bx_T, double gamma, double mu0,
                                                const Planar::Units& units);
```

The primitive vector is scaled by the §10 units: $W=(\rho/d,\ v_x/u,\ v_y/u,\ v_z/u,\ B_y/B_*,\ B_z/B_*,\ p/p_*)$. The field unit is formed with the `mu0` argument, $B_*=\sqrt{\mu_0 p_*}$, so the quasi-linear matrix $A(W_{ref})$ is Heaviside-normalized ($\mu_0=1$ in these units) for the caller's permeability. A non-finite or nonpositive `mu0` returns `regular = false`.

The function proceeds as follows:

1. Right eigenvectors are computed numerically as null vectors of $A-\lambda I$ (Gaussian elimination with full pivoting) and normalized to unit length.
2. The amplitudes solve $R\,a=\Delta W$.
3. The basis is declared irregular (`regular = false`, with a `reason`) if:
   - two eigenvalues coincide within $10^{-6}c_f$, for example $B_t=0$ or $B_x=0$;
   - $R$ is singular;
   - the amplification exceeds $10^{8}$.

The `mu0` argument is not used: the scaling uses `units.B_T()`, so `units.mu0` must equal the column's $\mu_0$.

### 4.8 `amps_mhd/config.hpp`: the strict configuration parser (Appendix B1)

#### Schema

```cpp
enum class ConfigType : std::uint8_t { real, count, integer, enumeration, boolean, string };  // ConfigTypeName()
struct RealRange { double min = -inf; bool min_inclusive = true; double max = +inf; bool max_inclusive = true;
  static RealRange Any();              // (-inf, +inf)
  static RealRange Positive();         // (0, +inf]
  static RealRange NonNegative();      // [0, +inf]
  static RealRange Closed(double lo, double hi);
  static RealRange Make(double lo, bool lo_incl, double hi, bool hi_incl); };
struct CountRange   { std::uint64_t min = 0; std::uint64_t max = UINT64_MAX; };
struct IntegerRange { std::int64_t  min = INT64_MIN; std::int64_t max = INT64_MAX; };

class ConfigSchema {
 public:
  Status AddReal       (const std::string& key, const std::string& unit_suffix, const RealRange&,   std::optional<double> def = {});
  Status AddCount      (const std::string& key, const std::string& unit_suffix, const CountRange&,  std::optional<std::uint64_t> def = {});
  Status AddInteger    (const std::string& key, const std::string& unit_suffix, const IntegerRange&, std::optional<std::int64_t> def = {});
  Status AddEnumeration(const std::string& key, const std::vector<std::string>& allowed, std::optional<std::string> def = {});
  Status AddBoolean    (const std::string& key, std::optional<bool> def = {});
  Status AddString     (const std::string& key, std::optional<std::string> def = {});
  const KeySpec* Find(const std::string& key) const;
  const std::map<std::string, KeySpec>& specs() const;
};
```

A key without a default is required. Schema errors are `invalid_input` and are returned by the `Add*` call:

- **Units in names.**
  - With an empty unit suffix, the key must match `[a-z][a-z0-9_]*`.
  - Otherwise the suffix must match `(_[A-Za-z0-9]+)+` and the key must end with it.
  - The remaining stem must match `[a-z][a-z0-9_]*` and must not end in `_`.
  - Examples: `length_m` with `_m`, `rho1_kg_m3` with `_kg_m3`, `bx_T` with `_T`.
- **Duplicate keys.** A key declared twice is refused, and the first declaration stays.
- **Real ranges.** A NaN bound or an empty interval is refused.
- **Count ranges.** `min > max` is refused.
- **Enumerations.**
  - An enumeration with no allowed tokens is refused.
  - Allowed values that are not tokens or appear twice are refused.
- **Defaults.** Every default is validated against its own range.

#### Parsing

```cpp
Result<ParsedConfig> ParseConfig(const std::string& input_bytes, const ConfigSchema& schema);
```

The deck grammar (every violation gives `invalid_input`, with the line number in the detail):

- **Encoding.**
  - The input must be UTF-8.
  - A byte-order mark is refused ("line 1").
  - NUL bytes and invalid UTF-8 are refused.
- **Lines.**
  - Lines are separated by LF. Leading and trailing whitespace (SP, HT, LF, VT, FF, CR) is trimmed.
  - Blank lines are ignored.
  - A `#` starts a comment only as the first non-blank character of a line. There are no inline comments.
- **Assignments.**
  - Every other line is `key=value`, split at the first `=`.
  - The key matches `[a-z][A-Za-z0-9_]*`.
  - The value is non-empty ASCII with no whitespace and no second `=`. Whitespace around `=` is therefore refused.
- **Keys.**
  - An unknown key is refused. When a declared key shares its stem with the unknown key, the message names it and its unit suffix as a unit-mismatch hint (for example `length_km` mentions `length_m`).
  - A duplicate key is refused, naming the line of its first occurrence.
  - A missing required key gives: `key 'x' (no line): required <type> key is missing`.
- **Values by type.**

  | Type | Accepted values |
  |---|---|
  | real | JSON number grammar. Overflow, underflow to zero and subnormal results are refused, and `-0` is stored as `+0`. The value must lie in its range. |
  | count | Decimal `0 … 2^64-1`, with no sign and no leading zeros. Range-checked. |
  | integer | Optional `-` (no `+`), no leading zeros. Range-checked. |
  | boolean | Exactly `true` or `false`. |
  | enumeration | One of the allowed tokens. |
  | string | A token `[A-Za-z0-9_.+/:@,-]+`. |

```cpp
class ParsedConfig {
 public:
  Result<double>        GetReal(const std::string& key) const;
  Result<std::uint64_t> GetCount(const std::string& key) const;
  Result<std::int64_t>  GetInteger(const std::string& key) const;
  Result<std::string>   GetEnumeration(const std::string& key) const;
  Result<bool>          GetBoolean(const std::string& key) const;
  Result<std::string>   GetString(const std::string& key) const;
  Result<std::size_t>   SourceLine(const std::string& key) const;   // 0 = schema default
  const std::string& input_bytes() const;      const std::string& input_sha256() const;
  const std::string& canonical_text() const;   const std::string& canonical_sha256() const;
};
```

A `Get*` call with an undeclared key or the wrong type returns `invalid_input`.

`canonical_text()` is the resolved deck. It contains every declared key, defaults included, in ascending byte order of the key, one `key=value` line each, LF-terminated. Reals are written with `%.17g`. `amhd-run` writes it to `resolved.txt`; its SHA-256 identifies the resolved configuration independently of formatting.

### 4.9 `amps_mhd/sha256.hpp`

This is a self-contained FIPS 180-4 SHA-256:

- `class Sha256` has `Reset()`, `Update(const void*, size_t)` and `Update(const std::string&)`;
- `Digest Finish()` returns 32 bytes and resets the object;
- `std::string DigestHex(const Digest&)` returns lowercase hex;
- `Sha256Hex(const void*, size_t)` and `Sha256Hex(const std::string&)` hash in one call.

### 4.10 `amps_mhd/result_row.hpp`: result rows and the run-directory protocol

```cpp
struct ResultRow {
  std::string name, status, reason, predecessor;      // status: PASS|FAIL|ERROR|SKIP|DIAGNOSTIC
  double measured = NaN;  std::string unit;  double threshold = NaN;
  std::string comparison;                              // "<", "<=", "==", "within", ...
  std::string oracle, max_location;  double elapsed_s = 0.0;
  std::vector<std::string> artifacts;
  std::vector<std::pair<std::string, std::string>> digests;
  std::vector<std::pair<std::string, double>> extra;
};
std::string RowToJson(const ResultRow&, const std::string& group, const std::string& token,
                      const std::string& executable, const std::string& executable_sha256);

class RunContext {
 public:
  static Result<RunContext> Open(const std::string& group_dir, const std::string& group,
                                 const std::string& test_name);
  Status Write(const ResultRow& row);          // appends to group_dir/rows/<test_name>.jsonl
  Result<std::string> ArtifactDir();           // creates group_dir/artifacts/<test_name>
  const std::string& token() const;  const std::string& group_dir() const;
  int count(const std::string& status) const;  // rows written by this context with that status
};
Result<std::pair<std::string, std::string>> ExecutableIdentity();   // (/proc/self/exe target, SHA-256)
Status MakeDirectories(const std::string& path);                     // mkdir -p, mode 0755
```

`RowToJson` emits one JSON object on one line, with keys in this order:

```text
name, status, reason, predecessor, measured, unit, threshold, comparison, oracle,
max_location, elapsed_s, artifacts[], digests{}, extra{}, group, run_token,
executable, executable_sha256
```

Non-finite numbers are written as `null`; finite numbers use `%.17g`.

`RunContext::Open` reads the run token from `group_dir/token`. If the file is missing, it returns `io_failure` ("missing run token … (group setup did not run)"). It also records the executable identity, which is stamped on every row. `Write` returns `io_failure` if the file cannot be appended.

The run-directory protocol ([Section 7.2](#72-begin-and-receipt-fixtures)):

```text
<build>/results/<group>/current/          group directory of the active run
    token                                 32 hex digits, written by amhd-receipt --begin
    rows/<test_name>.jsonl                one JSON row per line (RunContext::Write, --wrap)
    artifacts/<test_name>/...             profiles, attempt logs, tables
    receipt.txt                           written by amhd-receipt --check
<build>/results/<group>/run-<token>/      earlier runs, archived by the next --begin
```

### 4.11 The reference library

`reference/` is built as the `amhd_reference` target, in namespace `AMPS::MHD::Reference`, with headers in `reference/include/amps_mhd_reference/`. It provides:

- `SolveFastShock`, `ComputeJumpResiduals` and `FastMagnetosonicSpeed`;
- `SuddenPistonShock`;
- `LocateLeadingFront` with `FrontLocatorOptions`;
- `SolveGasRiemannStar` and `SolvePistonFace`;
- `RunLagrangianPiston` and file I/O for schema `amhd-lagrangian-reference-1`.

Its failures throw `ReferenceError` with an `ErrorKind`. A reference failure means "reference unavailable": the dependent row is `SKIP`, never `PASS`.

The two reference programs, `amhd-lagrangian-piston` and `amhd-reference-check-piston`, are documented in `reference/README.md`, together with the reference's equations, independence rules, CLI, output schema and limits.

---

## 5. Worked examples

Each listing below was compiled with the library's flags against the build-tree libraries, and run:

```bash
M=src/models/axisymmetric_mhd; B=<build>
c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -fno-fast-math -ffp-contract=off \
    -I$M/include -I$M/problems/planar/include example.cpp \
    $B/libamhd_problems.a $B/libamhd_solver.a -o example
```

Add `-I$M/analysis/include` and `$B/libamhd_analysis.a` before `libamhd_problems.a` when using `Analysis::`. Add `$B/libamhd_common.a` when using the parser, SHA-256 or result rows.

### 5.1 A planar step with error handling

This example runs a Brio–Wu-type step ($\gamma=2$, fields in Heaviside units times $\sqrt{\mu_0}$). It shows creation, advancing in two pieces with a knot, the error model, primitive access and the ledger.

```cpp
// step_example.cpp -- Brio-Wu-like planar step advanced with the planar column.
#include <cmath>
#include <cstdint>
#include <cstdio>

#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/problems/planar.hpp"
#include "amps_mhd/status.hpp"

using namespace AMPS::MHD;

int main() {
  const double gamma = 2.0;
  const double b = std::sqrt(kMu0);  // 1 Heaviside field unit in tesla

  // Two uniform states separated at x0 (lab frame, SI).  B.x is ignored in
  // the states; the shared normal field is Bx_T.
  Planar::StepProblem p;
  p.length_m = 1.0;
  p.x0_m = 0.5;
  p.Bx_T = 0.75 * b;
  p.left.rho = 1.0;
  p.left.p = 1.0;
  p.left.B = {0.0, 1.0 * b, 0.0};
  p.right.rho = 0.125;
  p.right.p = 0.1;
  p.right.B = {0.0, -1.0 * b, 0.0};

  const int n = 800;
  PlanarConfig cfg = Planar::StepConfig(p, n, gamma, kMu0);  // exterior ghosts both ends
  cfg.solver = FindFaceSolver("hlld").value();    // defaults shown explicitly
  cfg.reconstruction = Reconstruction::mc;
  cfg.integrator = Integrator::ssprk2;
  cfg.timestep = TimestepRule::cellwise;
  cfg.cfl = 0.35;
  cfg.knots_s = {0.05};                           // also land exactly on 0.05 s

  Result<PlanarColumn> made =
      PlanarColumn::Create(cfg, Planar::StepCells(p, p.x0_m, n, gamma, kMu0));
  if (!made.ok()) {                               // always Code::invalid_input or unsupported
    std::fprintf(stderr, "create: %s\n", made.error().Describe().c_str());
    return 2;
  }
  PlanarColumn& col = made.value();

  // Optional observer: called after every accepted step, read-only.
  std::uint64_t observed = 0;
  auto observer = [&observed](const PlanarColumn&) { ++observed; };

  for (double t : {0.05, 0.1}) {
    Status s = col.AdvanceTo(t, observer);
    if (!s.ok()) {
      const Error& e = s.error();
      // The column still holds its last accepted state (time col.time()).
      std::fprintf(stderr, "advance to %g s refused (%s): %s\n", t, CodeName(e.code),
                   e.Describe().c_str());
      return e.code == Code::exhausted ? 1 : 3;
    }
    std::printf("t=%.17g s steps=%llu rejected=%llu fallbacks=%llu\n", col.time(),
                static_cast<unsigned long long>(col.diagnostics().accepted_steps),
                static_cast<unsigned long long>(col.diagnostics().rejected_attempts),
                static_cast<unsigned long long>(col.diagnostics().solver_fallbacks));
  }

  // Cell-average primitives (SI) and the conservation ledger.
  for (int i = 0; i < n; i += 100) {
    Result<Primitive> q = col.primitive(i);
    if (!q.ok()) return 3;
    std::printf("x=%.6f m rho=%.6g kg/m3 p=%.6g Pa vx=%.6g m/s By=%.6g T\n", col.cell_center_m(i),
                q.value().rho, q.value().p, q.value().v.x, q.value().B.y);
  }
  for (int k = 0; k < kComponents; ++k)
    std::printf("%-10s residual=%.3e closure=%.3e\n", ComponentName(k),
                col.ledger()[k].residual(), col.ledger()[k].closure_relative());
  std::printf("observer calls=%llu\n", static_cast<unsigned long long>(observed));
  return 0;
}
```

The program prints the following on the reference toolchain (abridged):

```text
t=0.050000000000000003 s steps=436 rejected=0 fallbacks=0
t=0.10000000000000001 s steps=872 rejected=0 fallbacks=0
...
mass       residual=0.000e+00 closure=0.000e+00
momentum_x residual=-1.388e-17 closure=7.251e-17
...
observer calls=872
```

Points to note:

- Every `AdvanceTo` refusal leaves the column at its last accepted state. A caller may log `col.time()` and the diagnostics, or call `AdvanceTo` again after changing nothing (the outcome is deterministic).
- `Error::epoch` tells how many steps were accepted before the refusal.
- An `exhausted` error carries the last rejection reason in its detail. With `attempt_log_min_steps`/`attempt_log_min_time_s` set, `diagnostics().attempts` holds the full record.

### 5.2 A moving-wall piston

This example runs the §9.3 ramped piston with $B_n=0.1B_*$.

```cpp
// piston_example.cpp -- §9.3 ramped piston with B_n = 0.1 B*.
#include <cstdio>

#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/problems/planar.hpp"

using namespace AMPS::MHD;

int main() {
  const Planar::Units units;          // d, u, p*, B* of §10
  Planar::PistonProblem pp;           // §9.1 defaults: rho1 = d, U = a1 = 1.4e6 m/s, L = 2e9 m
  pp.ramp_s = 40.0;                   // T_r; 0 would select the sudden start
  pp.Bn_T = 0.1 * units.B_T();

  const int n = 1600;
  PlanarConfig cfg = Planar::PistonConfig(pp, n, kMu0);  // moving wall left, ambient right,
                                                         // knot at T_r
  cfg.knots_s.push_back(135.0);       // keep knots strictly increasing
  auto made = PlanarColumn::Create(cfg, Planar::PistonCells(pp, n, kMu0));
  if (!made.ok()) {
    std::fprintf(stderr, "%s\n", made.error().Describe().c_str());
    return 2;
  }
  PlanarColumn& col = made.value();
  Status s = col.AdvanceTo(180.0);
  if (!s.ok()) {
    std::fprintf(stderr, "%s\n", s.error().Describe().c_str());
    return 1;
  }
  const auto& L = col.ledger();
  std::printf("x_w(180 s) = %.17g m (exact %.17g m)\n", col.left_position_m(),
              pp.displacement(180.0));
  std::printf("wall work = %.9e J/m2, wall energy receipt = %.9e J/m2\n", col.wall_work_J_m2(),
              L[kEnergy].left_receipt);
  std::printf("wall mass receipt = %g kg/m2 (exactly zero), max wall discard = %g\n",
              L[kMass].left_receipt, col.diagnostics().max_wall_discard);
  for (int k = 0; k < kComponents; ++k)
    std::printf("%-10s closure %.3e\n", ComponentName(k), L[k].closure_relative());
  return 0;
}
```

Output on the reference toolchain:

```text
x_w(180 s) = 224000000 m (exact 224000000 m)
wall work = 1.054722149e+04 J/m2, wall energy receipt = 1.054722149e+04 J/m2
wall mass receipt = 0 kg/m2 (exactly zero), max wall discard = 2.04289e-16
mass       closure 0.000e+00
...
energy     closure 3.646e-17
```

With $B_n\neq0$ the wall work includes the constant magnetic stress term $-\frac{B_n^2}{2\mu_0}x_w$. Here that term is $-5\times10^{-8}\,\mathrm{Pa}\times2.24\times10^8\,\mathrm m=-11.2$ J m⁻².

For the sudden start, set `pp.ramp_s = 0`. Compare with the exact solution through `Analysis::SuddenExactCells` and `Analysis::ScoreWallHeating`. Obtain `SuddenExact` from an independent oracle; `tests/support/oracle_adapter.cpp` (`SuddenPistonOracle`) shows how to get it from `Reference::SuddenPistonShock`.

### 5.3 Calling the face kernel directly

```cpp
#include <cstdio>
#include "amps_mhd/riemann.hpp"
#include "amps_mhd/status.hpp"
using namespace AMPS::MHD;

int main() {
  FaceInput in;
  in.minus = {1e-17, 1e-5, {2e5, 1e5, 0.0}, {0.0, 2.8e-6, 0.0}};   // rho, p, v, B (n, t1, t2)
  in.plus  = in.minus;
  in.Bn_T = 2.0e-6;                // shared normal field; B.x of the states is ignored
  in.face_speed_m_s = 5e4;         // face translating along +n
  SolverOptions opt;               // solver "hlld", gamma 5/3, mu0 = kMu0
  Result<FaceFlux> r = SolveFace(in, opt);
  if (!r.ok()) { std::fprintf(stderr, "%s\n", r.error().Describe().c_str()); return 1; }
  const FaceFlux exact = PhysicalFlux(in.minus, in.Bn_T, in.face_speed_m_s, opt.gamma, opt.mu0);
  std::printf("mass %.17g vs %.17g; branch %s; fallback %s\n", r.value().mass, exact.mass,
              BranchName(r.value().branch), FallbackName(r.value().fallback));
  return 0;
}
```

For equal states the result reproduces `PhysicalFlux` to rounding. On the reference toolchain this prints `mass 1.4999999999999978e-12 vs 1.5000000000000001e-12; branch left_double_star; fallback none`. Only `libamhd_solver.a` is needed to link it.

### 5.4 Linking from another AMPS application

> **Authorization.** Using this library inside an AMPS application (for example `srcSEP`) is **not authorized** by part 1 (§3.5; Appendix F rows 01 and 11). This section documents only the build mechanics, for use after such a decision.

The default AMPS build (`Makefile` and `ampsConfig.pl`) does not compile this library. An application that adopts it builds the static libraries it needs with the library's makefile, in a build directory of its own, and links them. There are no install or export rules. The library goals build one library each, not the libraries it uses, so every library is named. From the AMPS root:

```bash
m=$PWD/src/models/axisymmetric_mhd
b=$PWD/test_output/my-consumer/amhd-build              # outside the library and outside src/
make -f "$m/makefile" AMHD_BUILD="$b" AMHD_SOLAR=0 -j 4 \
     amhd_solver amhd_problems amhd_analysis amhd_common
c++ -std=c++17 -O3 -DNDEBUG -fno-fast-math -ffp-contract=off \
    -I"$m/include" -I"$m/problems/planar/include" -I"$m/problems/meridian/include" \
    -I"$m/analysis/include" -o my_tool my_tool.cpp \
    "$b/libamhd_analysis.a" "$b/libamhd_problems.a" "$b/libamhd_solver.a" "$b/libamhd_common.a"
```

This consumer pattern was verified on 28 December 2026 with `piston_example.cpp` from [Section 5.2](#52-a-moving-wall-piston), compiled with the library's warning flags as well: the four libraries built without a warning, and the program ran and printed the exact wall position and zero closures. Notes:

- **Libraries.**
  - `libamhd_solver.a` provides the face kernel and column.
  - `libamhd_problems.a` adds the planar pack.
  - `libamhd_analysis.a` adds scoring.
  - `libamhd_common.a` provides the parser, SHA-256 and rows.
  - Give them in this order on the link line: a library before the libraries it uses.
  - `make print-build` prints the include directories and libraries of every target ([Section 2.9](#29-the-makefile-goals-build-tree-and-rules)).
- **Floating-point flags.** Many state functions are `inline` in the headers (`ToPrimitive`, `FastSpeed`, `CompensatedSum`), so they compile with the **consumer's** flags. Use `-fno-fast-math -ffp-contract=off` in the consumer to keep the arithmetic identical to the library's own tests.
- **Build directory.** Keep the library's build directory outside `src/` (see [Section 2.7](#27-why-the-default-amps-build-is-unaffected)).
- **Build type.** Without `AMHD_BUILD_TYPE` the libraries are built as `Release`.
- **MPI.** `libamhd_solver.a` names no MPI function. An application on several processes also needs `libamhd_mpi.a` (built with `AMHD_MPI=1`) and gives the solver its communicator ([Section 11.5](#115-amps_mhdmeridian_solverhpp-the-update), "A mesh over several processes"). EXPERIMENTAL.

---

## 6. The `amhd-run` driver

### 6.1 Command line

```text
amhd-run --input DECK --output DIR
         [--max-outputs N] [--restart BUNDLE --restart-identity HEX]
         [--compare-columns] [--grid PRxPTHETA]
```

`--input` and `--output` are required. The options in brackets exist only for part 2: `--max-outputs`, `--restart` and `--restart-identity` for the spherical-meridian problems of stage A ([Section 11.11](#1111-two-dimensional-runs-with-amhd-run)) and the cap of stage B, `--compare-columns` for the cap only ([Section 12.9](#129-running-a-cap-with-amhd-run)), and `--grid` for a program built with `AMHD_MPI=1`, on both two-dimensional paths ([Section 11.11.11](#111111-several-processes)). A planar run that states one of them is refused. `--compare-columns` takes no value; every other option takes one value. Each may be given once. The order is free. Errors give exit status 2:

- an unknown option prints `unknown option <opt>`;
- an option given twice prints `option <opt> given twice`, and an empty value prints `option <opt> needs a value`;
- a wrong argument count or a missing required option prints the usage line.

The value of `problem` in the deck selects the path and the deck schema. This chapter describes the planar path (`planar-step`, `planar-piston`); the spherical-meridian path, which is EXPERIMENTAL, is described in [Section 11.11](#1111-two-dimensional-runs-with-amhd-run).

The driver runs these steps:

1. Read the deck bytes. An unreadable deck gives exit 3.
2. Find the `problem=` value with a pre-scan that separates lines, keys and values exactly as the strict parser does. Of several `problem` lines the last is taken, and the strict parser then refuses the duplicate. In a build with `AMHD_SOLAR=1`, `solar-cap-1` is handed to the cap path of Section 12.9. A spherical-meridian problem is handed to the path of Section 11.11. Every other value is checked against the planar allowlist; a problem outside it gives exit 2 with `unsupported`.
3. Build the problem's schema and parse the deck strictly. Any deck error gives exit 2.
4. Build the problem and the column with `PlanarColumn::Create`. Errors give exit 2.
5. Create `DIR` with one exclusive `mkdir`. A directory, a file or a link of that name is refused (exit 3, "output directory exists; refusing to overwrite"), and of two invocations with the same `--output` only one proceeds. Missing parent directories are created. Any other failure is exit 3 with the reason the operating system gave.
6. Advance through the output times and write the outputs.

Error messages go to standard error, prefixed `amhd-run: `.

### 6.2 Deck keys (schema `amhd-run-1`)

The deck grammar is that of [Section 4.8](#48-amps_mhdconfighpp-the-strict-configuration-parser-appendix-b1): one `key=value` per line, no spaces around `=` and no inline comments.

Common keys:

| Key | Type | Range / values | Default | Meaning |
|---|---|---|---|---|
| `schema` | enumeration | `amhd-run-1` | required | Deck schema version. |
| `problem` | string | `planar-step`, `planar-piston` (allowlist of this path; the meridian problems are in Section 11.11) | required | Problem pack entry. |
| `geometry` | enumeration | `planar` | required | The only geometry of this path. |
| `frame` | enumeration | `controlled-inertial` | required | Laboratory inertial frame. |
| `cells` | count | 1 … 10,000,000 | required | Number of cells. |
| `length_m` | real | (0, ∞] | required | Domain length, m. |
| `gamma` | real | (1, 10] | required | Adiabatic index. |
| `solver` | enumeration | every registered face-solver name (built-ins `hll`, `hlld`) | `hlld` | Face solver ([Section 4.3.5](#435-face-solvers-amps_mhdface_solverhpp)); recorded in the manifest with its description. |
| `flux_correction` | enumeration | `none` and every registered correction name (built-in `shock-layer`) | `none` | Optional stage-flux correction ([Section 4.3.6](#436-stage-flux-corrections-amps_mhdflux_correctionhpp)); recorded in the manifest with its description and counters. |
| `reconstruction` | enumeration | `constant`, `mc` | `mc` | Reconstruction. |
| `integrator` | enumeration | `euler`, `ssprk2` | `ssprk2` | Time integrator. |
| `timestep` | enumeration | `cellwise`, `global` | `cellwise` | Timestep rule. |
| `cfl` | real | (0, 1] | 0.35 | CFL number. `Create` also enforces ≤ 0.5 for `mc`. |
| `max_halvings` | count | 0 … 60 | 8 | Retry budget. |
| `start_s` | real | exactly 0 | 0 | Start time. Only 0 is accepted; the planar path has no restart. |
| `stop_s` | real | (0, ∞] | required | Final time, s. |
| `output_stride_s` | real | (0, ∞] | required | Output interval, s. |

`planar-step` keys (the left/right states are in the lab frame, SI):

| Key | Range | Meaning |
|---|---|---|
| `bx_T` | any finite real | Uniform normal field $B_x$, T. |
| `jump_m` | [0, `length_m`] | Initial jump position from the left end, m. A value above `length_m` gives exit 2 ("jump_m lies outside the domain"). |
| `left_rho_kg_m3`, `right_rho_kg_m3` | (0, ∞] | Density. |
| `left_p_Pa`, `right_p_Pa` | (0, ∞] | Thermal pressure. |
| `left_vx_m_s`, `left_vy_m_s`, `left_vz_m_s` (and `right_…`) | any | Velocity. |
| `left_by_T`, `left_bz_T` (and `right_…`) | any | Transverse field. |

The step problem uses exterior boundaries on both ends, fixed to the two states.

`planar-piston` keys:

| Key | Range | Meaning |
|---|---|---|
| `rho1_kg_m3` | (0, ∞] | Ambient density. |
| `a1_m_s` | (0, ∞] | Ambient sound speed; $p_1=\rho_1a_1^2/\gamma$. |
| `piston_speed_m_s` | (0, ∞] | Final piston speed $U$. |
| `bn_T` | any | Uniform normal field. |
| `ramp_s` | [0, ∞] | $T_r$; 0 selects the sudden start. |

The piston problem places a moving wall on the left, the ambient exterior on the right and a rigidly translating grid starting at $x=0$.

All keys of the other problem are unknown keys and are refused.

### 6.3 Output times

The output times are $k\cdot$`output_stride_s` for $k=1,2,\dots$ while $k\cdot\mathrm{stride}<\mathrm{stop}\,(1-10^{-15})$, followed by `stop_s`. All output times become knots, so the integrator lands on them exactly; for pistons, $T_r$ is also a knot. No output is written for $t=0$. A deck with `stop_s / output_stride_s` above 10,000 is refused with exit status 2, because each output is a full-column profile file.

### 6.4 Outputs (all in `DIR`)

| File | Contents |
|---|---|
| `input.txt` | The input deck, byte for byte. |
| `resolved.txt` | `ParsedConfig::canonical_text()`: every key including defaults, sorted, reals in `%.17g`. |
| `series.tsv` | Header plus one row per output time. Columns: `t_s`, `accepted_steps`, `rejected_attempts`, `solver_fallbacks`, `slope_reductions`, `left_position_m`, `wall_work_J_m2`, `residual_mass`, `residual_momentum_x`, `residual_momentum_y`, `residual_momentum_z`, `residual_B_y`, `residual_B_z`, `residual_energy`, `min_internal_fraction`. The residuals are `LedgerRow::residual()` (cell-integral units). |
| `profile_<k>.tsv` | One file per output, with `k = 0, 1, …` in output order. The first line is `# t_s=<time>` in `%.17g`. Then a header `x_m rho_kg_m3 p_Pa vx_m_s vy_m_s vz_m_s bx_T by_T bz_T` (tab-separated) and one line per cell: the lab cell center and the cell-average primitives, in `%.17g`. |
| `manifest.txt` | `schema=amhd-run-manifest-3`, `problem`, `input_sha256`, `resolved_sha256`, `executable`, `executable_sha256`, `mu0_H_m=1.25663706212e-6`, `solver`, `solver_description`, `flux_correction` (`none` without one), `flux_correction_description`, `flux_correction_layers_corrected`, `flux_correction_faces_corrected` (counts over all stages, rejected attempts included), `initial_data_contain_shock_jump`, `limitation_label`, for `planar-piston` also `piston_ramp_s` and `piston_ramp_rule` (see below), `scope=planar pack only (owner decision 01, part 1, 2026-12-18); serial; offline`, `exit_status`, `failure` (the error description, empty on success). |

Use the `t_s` column of `series.tsv` (`%.17g`) for exact times.

**Class of the initial data in the manifest.** DECISIONS item 20, term 5, requires that each run manifest records whether the initial data contain a shock jump, and that such runs carry the limitation label (the scope rule is DECISIONS item 19). Version 2 of the manifest schema added these keys. Version 3 has the same keys and a third value, `unclassified`, for a piston with a ramp (the owner's decision, DECISIONS item 29). The rule for the piston is decided; the rule for `planar-step` and the wording of the two labels are **proposed** (DECISIONS item 28) and are not approved.

| Key | Value |
|---|---|
| `initial_data_contain_shock_jump` | `true`, `false` or `unclassified` |
| `limitation_label` | `none`; or `ACCEPTED LIMITATION: a shock started from a jump in the initial data is outside the qualified scope (DECISIONS.md item 19)`; or, with `unclassified`, `NOT CLASSIFIED: a piston with a ramp is inside the qualified scope only if the ramp drives the shock smoothly, and no approved rule decides that from the ramp time (DECISIONS.md items 19 and 29)` |
| `piston_ramp_s` | `planar-piston` only: the ramp time of the deck in seconds, written with `%.17g` |
| `piston_ramp_rule` | `planar-piston` only: `every-run-labelled` |

- `planar-step`: the answer is `false` when the two states are equal or differ in density alone, which is the contact that item 19 keeps in scope. Every other difference gives `true`. The Riemann problem is not solved, so a step that opens into rarefactions only is labelled as well: the label may be carried without need, and it is never omitted.
- `planar-piston`: **every piston run carries a label** (DECISIONS item 29). The answer is `true` for `ramp_s=0` (the sudden start), with the label of a jump, and `unclassified` for every positive `ramp_s`, with the second label. No ramp is recorded as `false`: a ramp far shorter than the response time of the gas starts what is in effect a shock from a jump, and no approved threshold separates such a ramp from a smooth one. The second label states that the question is open. It does not say that the run is outside the qualified scope, and the qualified smooth piston of proposal §9.3 carries it too. Every piston manifest records the ramp time and the name of the rule, so that each run can be judged again when the owner sets a threshold.

### 6.5 Exit codes

| Code | Meaning |
|---|---|
| 0 | Success. All outputs were written. |
| 1 | The evolution was refused (`AdvanceTo` failed). The series row and profile for the **last accepted state** are written for the output being attempted, the run stops, the manifest records `exit_status=1` and `failure`, and the message goes to standard error. |
| 2 | Invalid or unsupported input: usage, allowlist, schema, deck parse, `jump_m` outside the domain, more than 10,000 outputs, or a `Create` refusal. |
| 3 | The system refused a resource: an unreadable deck, an existing output directory (or a file of that name), a directory that cannot be created, a failed write of any output file (every file is flushed and checked), or memory that ran out (`std::bad_alloc`; the column is allocated before the output directory is created, so a deck that is too large for the machine leaves no directory). |

### 6.6 Example decks

`examples/planar-brio-wu.in` is a Brio–Wu-type MHD shock tube:

- $\gamma=2$, 800 cells on 1 m, jump at 0.5 m, outputs at 0.05 and 0.1 s;
- $B_x=0.75\sqrt{\mu_0}$ T;
- $B_y=\pm\sqrt{\mu_0}$ T;
- $\rho=1/0.125$ kg m⁻³ and $p=1/0.1$ Pa.

```bash
<build>/amhd-run --input src/models/axisymmetric_mhd/examples/planar-brio-wu.in --output test_output/axisymmetric_mhd/bw-1
```

`examples/planar-piston-ramp.in` is the §9.3 ramped piston with $B_n=0$:

- 1600 cells on $2\times10^9$ m;
- $\rho_1=10^{-17}$ kg m⁻³, $a_1=U=1.4\times10^6$ m s⁻¹, $T_r=40$ s;
- outputs every 45 s up to 180 s.

At 180 s, `left_position_m` in `series.tsv` is exactly $2.24\times10^8$ m.

```bash
<build>/amhd-run --input src/models/axisymmetric_mhd/examples/planar-piston-ramp.in --output test_output/axisymmetric_mhd/ramp-1
```

`examples/planar-fast-shock.in` is the plane fast shock of the frozen case BDAY-PMHD01 with the opt-in `shock-layer` correction:

- 400 cells on $2\times10^9$ m, jump at $7\times10^8$ m, outputs at 90 and 180 s;
- the two states are the exact jump-condition pair of the independent reference, to 17 digits; the shock moves toward $+x$ at 2600 km s⁻¹;
- `flux_correction=shock-layer`. The manifest then reports `flux_correction_layers_corrected=704` (two stages of 352 steps).

Set `flux_correction=none`, or delete the key, to run the base scheme on the same states.

```bash
<build>/amhd-run --input src/models/axisymmetric_mhd/examples/planar-fast-shock.in --output test_output/axisymmetric_mhd/fast-shock-1
```

These decks are examples, not verification evidence. The verification rows come only from the test groups ([Chapter 7](#7-verification-system)).

---

## 7. Verification system

### 7.1 The four groups

Each test of the test table belongs to one **group** (the key `group`; under CTest it was a label, and older texts call the groups "CTest groups"):

| Group | Purpose | Members (test names, without the group prefix) |
|---|---|---|
| `general` | Unit tests of the generic library; no solar dependency. | `face_kernel`, `degeneracy`, `solver_registry`, `config`, `reference_{planar_jump, leading_front, gas_riemann}` (wrapped); `column`, `flux_correction` (rows); `receipt_self_test`; `no_amps_placeholders`. See [Section 7.8](#78-the-reference-ladder-fixture). |
| `bounded` | Fast rows: the unit tests again, the bounded §10 meshes (candidate and historical) and the uniform-translation piston checks. | `face_kernel`, `degeneracy`, `solver_registry`, `config`, `column`, `flux_correction`, `pmhd_hlld2`, `pmhd_historical`, `piston_uniform` |
| `planar-release` | Every §9.2, §9.3 and §10 row of the candidate `hlld2`: the mandatory rows and its two accepted limitations. | `pmhd_bounded`, `pmhd_deep`, `piston_sudden`, `lagrangian_sudden_verification`, `lagrangian_reference_{25600_dt1, 51200_dt1, 102400_dt1, 102400_dt0p5}`, `piston_ramp` |
| `qualification` | The historical replay on deep meshes, the §10 diagnostic matrix, and the rows of the experimental method `hlld2+shock-layer` (no release vote). | `pmhd_historical_deep`, `matrix_{hll1, hlld1, hll2, hlld2, hlld2_shock_layer}`, `piston_matrix`, `pmhd_bounded_shock_layer`, `pmhd_deep_shock_layer`, `piston_sudden_shock_layer`, `piston_ramp_shock_layer` |

Every group also has `<group>.begin` and `<group>.receipt` ([Section 7.2](#72-begin-and-receipt-fixtures)).

A fifth group, `meridian`, holds the stage A rows of part 2. It is experimental. Its gates were approved on 20 December 2026; see [Section 11.10](#1110-verification-the-group-meridian). A sixth group, `solar`, holds the stage B rows of part 2. It exists only in a build with `AMHD_SOLAR=1` and is experimental. Its gates were approved on 20 December 2026 (DECISIONS item 30), and those of the shock-front switch on 22 December 2026 (DECISIONS item 35); see [Section 12.12](#1212-verification-the-group-solar).

Two more groups test the solver on a mesh that is cut into pieces: `parallel` inside one process, and `parallel-mpi` on several processes, only in a build with `AMHD_MPI=1`. Both need `AMHD_SOLAR=1`. Their rows and gates were approved on 30 December 2026 (DECISIONS item 83); see [Section 7.13](#713-the-groups-parallel-and-parallel-mpi).

The schemes are defined in `tests/support`:

- `hll1`, `hlld1`: piecewise constant, forward Euler, global CFL. This is the historical fixture's method.
- `hll2`, `hlld2`: MC, SSP-RK2, cellwise CFL. `hlld2` is the release scheme (the default of `amhd-run`).
- `hlld2+shock-layer`: `hlld2` with the opt-in flux correction. It is experimental. Its rows are scored against the same frozen gates, in the `qualification` group.

`qualification.piston_ramp_shock_layer` reads the Lagrangian reference written by the `planar-release` group of the same build tree ([Section 7.8](#78-the-reference-ladder-fixture)). Run `planar-release` first, as the review script does. Without a verified reference its rows are `SKIP` and the `qualification` receipt fails.

### 7.2 Begin and receipt fixtures

The fixture tests are entries of the test table `tests/test_table.txt` ([Section 7.10](#710-the-test-table-and-the-runner)):

- **`<group>.begin`** sets up the fixture `amhd_<group>` (`sets-up amhd_<group>`). It runs `amhd-receipt --begin --group-dir <build>/results/<group>/current`, which:
  1. archives an existing `current/` as `<build>/results/<group>/run-<old token>` (with `.1`, `.2`, … appended on a name collision, and `run-untokened` if there was no token);
  2. creates `current/rows/`;
  3. writes a fresh random 32-hex-digit `token`.

  Nothing is overwritten.
- **Row tests** need it (`needs amhd_<group>`). Each writes rows stamped with the token and its own executable path and SHA-256.
- **`<group>.receipt`** cleans it up (`cleans-up amhd_<group>`), so it runs after every member, even after failures. It runs `amhd-receipt --check --group-dir … --expected tests/expected/<group>.txt`.

**The receipt, not the exit status of the runner, decides coverage** (E2). It fails on any of these:

- a missing row;
- a row with a stale token, from a previous run;
- a row whose executable digest no longer matches the file on disk (a rebuilt binary) or whose executable is unreadable;
- a status that differs from the inventory;
- an unexpected row;
- a duplicated row;
- a non-`DIAGNOSTIC` row under a `prefix` entry;
- a `prefix` entry with no rows;
- an unparsable row.

It writes `receipt.txt` and prints each problem and each accepted limitation by name. The last line is one of:

| Last line | Meaning | Exit |
|---|---|---|
| `RECEIPT PASS` | Every row has its required status. | 0 |
| `RECEIPT PASS WITH n ACCEPTED LIMITATION(S)` | Every mandatory row has its required status, and `n` rows held as accepted limitations are `FAIL` as recorded. This is not a clean pass and must not be reported as one. | 0 |
| `RECEIPT FAIL` | At least one problem. | 1 |

The receipt covers only rows. Tests that write no rows are outside it, and their outcome appears only in the runner's result:

- `general.receipt_self_test`;
- `general.no_amps_placeholders`.

The reference package's unit tests run in `general` through `amhd-receipt --wrap`, as rows `reference_planar_jump`, `reference_leading_front` and `reference_gas_riemann`, so their failure is visible in the receipt.

Read both the receipt and the runner's summary.

### 7.3 Inventories and status vocabulary

The inventories are `tests/expected/<group>.txt`. They were written from the proposal's required checks (E2/E4, §§7, 9.2, 9.3, 10), not from run output, and revised once by an owner decision (DECISIONS item 19; see below). Each line has one of three forms:

```text
<row-name> PASS|FAIL|DIAGNOSTIC       the row must exist with exactly this status
<row-name> LIMITATION                 an accepted limitation: the row must exist with status FAIL
prefix <row-prefix> DIAGNOSTIC        any number (>= 1) of DIAGNOSTIC rows with this prefix
# comment
```

**Accepted limitations.** A `LIMITATION` entry is a row that a versioned owner decision removed from the mandatory set after it failed.

- The row is scored against its unchanged gate and stays `FAIL` on record.
- The receipt lists it and reads `PASS WITH n ACCEPTED LIMITATION(S)`.
- If the row has any other status, including `PASS`, the receipt fails. The inventory then needs a new decision; it cannot go stale silently.
- The two entries are `hlld2.PMHD01.deep.local` and `hlld2.PMHD02.deep.local` (step-started shocks; DECISIONS item 19). Only the owner adds one.

**Rows recorded as FAIL are named twice.** The test that writes them receives `--expected-fail <row>[,<row>…]` in the test table. `amhd-planar-benchmark` then exits 0 only when exactly those rows fail. The receipt checks the same statuses independently against the inventory.

- `planar-release.pmhd_deep`: the two accepted limitations.
- `qualification.pmhd_bounded_shock_layer`: the two bounded convergence-ratio rows of the experimental method, which its inventory records as `FAIL`.

An inventory may require a `FAIL`. The qualification inventory requires `historical.PMHD01.deep.local FAIL` and `historical.PMHD02.deep.local FAIL`. This is the §10 rule "the historical failures stand": the replay must reproduce the archived classification. An unexpected PASS there is also a receipt failure.

`SKIP` and `ERROR` can never satisfy an inventory entry. A blocked or broken row therefore always fails the receipt.

Rows per group:

- `general`: 38 entries;
- `bounded`: 65 entries;
- `planar-release`: 48 entries, two of them `LIMITATION`;
- `qualification`: 65 named entries (18 historical, 47 of the experimental method) plus `prefix matrix. DIAGNOSTIC`;
- `meridian` (stage A, [Section 11.10](#1110-verification-the-group-meridian)): 78 named entries, six of them `LIMITATION`, plus three DIAGNOSTIC prefixes.

Row-name patterns:

| Pattern | Producer | Meaning |
|---|---|---|
| `face_kernel`, `degeneracy`, `solver_registry`, `config`, `reference_{planar_jump, leading_front, gas_riemann}`, `lagrangian_sudden_verification` | `amhd-receipt --wrap` | One row from the wrapped program's exit code. Details are in the test's log (`logs/<test>.log` of the runner's records). |
| `column.<check>` | `amhd-test-column` | Column-level checks (GCL, Galilean, mirror, contact, closure, wall mass/work, landing, ramp position, halving, refusals, characteristic projection). |
| `correction.<check>` | `amhd-test-flux-correction` | The flux-correction interface and the built-in `shock-layer` correction: 18 rows, including the negative controls ([Section 4.3.6](#436-stage-flux-corrections-amps_mhdflux_correctionhpp)). |
| `hlld2+shock-layer.<…>` | `amhd-planar-benchmark`, `amhd-piston` | The same §9.2, §9.3 and §10 rows as `hlld2.<…>`, for the experimental method (`qualification` group). |
| `<scheme>.PMHD0n.<mesh>.<check>` | `amhd-planar-benchmark` | §10 rows. `<scheme>` is `hlld2` (release) or `historical`. `<mesh>` is `bounded` (400/800/1600) or `deep` (1600/3200/6400). `<check>` is `convergence`, `position`, `conservation`, `boundary`, `contact_pressure` (PMHD03), `local` (deep only) or `reproduction` (historical). |
| `<scheme>.PMHD04.refusal` | `amhd-planar-benchmark` | §10 refusal checks. |
| `matrix.<scheme>.PMHD0n.<n>.local`, `….subcell_offset.6400.local`, `….mirror.6400.local` | `amhd-planar-benchmark --role matrix` | Diagnostic matrix (`DIAGNOSTIC`). |
| `piston.uniform_translation.{bn0,bn01}` | `amhd-piston --role uniform` | A uniform state on the translating mesh stays bitwise uniform (§9.3). |
| `hlld2.piston_sudden.{bn0,bn01}.{speed,work,conservation,boundary}`; `….wall_heating` | `amhd-piston --role sudden` | §9.2 gates on the finest grid; wall heating is `DIAGNOSTIC`. |
| `matrix.piston_sudden.<scheme>.<tag>.*` | `amhd-piston --role sudden-matrix` | §9.2 controls for `hll1`, `hlld1`, `hll2` (`DIAGNOSTIC`). |
| `hlld2.piston_ramp.reference`; `hlld2.piston_ramp.{bn0,bn01}.{speed,work,local}` | `amhd-piston --role ramp` | §9.3 reference qualification and driven gates. |

### 7.4 Row fields and where results go

Each row is one line of JSON (see [Section 4.10](#410-amps_mhdresult_rowhpp-result-rows-and-the-run-directory-protocol)):

| Field | Meaning |
|---|---|
| `name` | Row name. |
| `status` | `PASS`, `FAIL`, `ERROR`, `SKIP` or `DIAGNOSTIC`. |
| `reason` | Human-readable explanation. |
| `predecessor` | The gate this row depends on (empty if none). A `SKIP` names its blocking predecessor here. |
| `measured`, `unit`, `threshold`, `comparison` | The evaluated quantity and criterion. `null` when not applicable. |
| `oracle` | The independent reference or identity used. |
| `max_location` | Where the worst value occurred (field, position, side). |
| `elapsed_s` | Wall time of the measurement. |
| `artifacts` | Paths of profiles and tables under `artifacts/<test>/`. |
| `digests` | SHA-256 of inputs or artifacts where recorded. |
| `extra` | Additional named numbers, for example the values on each level. |
| `group`, `run_token` | Group and run identity. |
| `executable`, `executable_sha256` | The binary that produced the row. |

All results stay in the build tree:

```text
<build>/results/<group>/current/{token, rows/, artifacts/, receipt.txt}
<build>/results/<group>/run-<token>/          previous runs (archived by the next begin)
<build>/results/lagrangian-reference/ramp_<L>_dt<F>.txt   §9.3 reference ladder
<build>/results/receipt-self-test/current/    receipt self-test scratch
```

Build in a fresh job directory under `test_output/axisymmetric_mhd/` (as `run_review.sh` does) so that each campaign is preserved. To publish a result, copy the whole `results/<group>/current` directory together with the build log and the runner's records. Do not edit rows.

### 7.5 Running the groups

Run the groups with the runner from the AMPS root ([Section 7.10](#710-the-test-table-and-the-runner)); `$job/amps` and `$job/build` are those of [Section 2.2](#22-build-and-test). The time limits below are the `limit` values of the test table, not measured run times.

| Command (after `"$job/amps" --build "$PWD/$job/build"`) | Contents and limits |
|---|---|
| `--group general --output-on-failure` | Seconds. Unit tests: 300 s limit each; column: 600 s. |
| `--group bounded --output-on-failure` | Bounded meshes: 1800 s limit per benchmark test. |
| `--group planar-release --output-on-failure` | Deep meshes: 3600 s. Sudden piston: 3600 s. Reference sudden verification: 1800 s. Reference ladder: 1,800–28,800 s per level. Ramp: 3600 s. Expect about an hour or more. |
| `--group qualification --output-on-failure` | Historical deep replay: 3600 s. Matrix: 7200 s per scheme. Piston matrix: 7200 s. Experimental method: 1800–3600 s per test. Run it after `planar-release` in the same build tree. |
| `--group reference --output-on-failure` | Reference unit, refusal and 25,600-interval piston tests: 120–900 s limits. |
| `--group reference-ladder --output-on-failure` | Reference self-check ladder: 3600–28,800 s limits. |

Use `--jobs N` to run members in parallel. The fixtures keep `begin` first and `receipt` last. A group name is exact, not a pattern: `--group reference` selects only the short reference tests, not `reference-ladder`.

**Running one member.** If you select a single test with `--test`, the runner adds its fixture's `begin` and `receipt`. The receipt then fails, because the other rows are missing. That is the intended behaviour: a partial run never yields a receipt PASS. The rows of the selected test are in `results/<group>/current/rows/`. To run a row test without the receipt, run its program by hand as below.

The row-test executables can also be run by hand, after `amhd-receipt --begin --group-dir DIR`:

```text
amhd-planar-benchmark --group-dir DIR --group G --test-name NAME
                      [--role release|historical|matrix] [--scheme hll1|hlld1|hll2|hlld2]
                      [--mesh bounded|deep] --cases PMHD01,PMHD02,PMHD03,PMHD04
amhd-piston           --group-dir DIR --group G --test-name NAME
                      --role uniform|sudden|sudden-matrix|ramp [--scheme S] [--reference-dir D]
amhd-test-column      --group-dir DIR --group G [--test-name NAME]
```

Defaults: `--role release`; `--scheme hlld2`, or `hll1` for `historical`; `--mesh bounded`. The `ramp` role needs `--reference-dir`. Unknown or repeated options give exit 2.

Exit codes:

- `amhd-planar-benchmark`:
  - for `historical`, 1 on any `ERROR` or a failed reproduction (its frozen local FAILs are expected);
  - for the other roles, 1 on any `FAIL` or `ERROR`.
- `amhd-piston`: 1 on any `FAIL`, `ERROR` or `SKIP`.
- `amhd-test-column`: 1 on any failure.
- All three: 2 on usage errors.

### 7.6 What the test programs check

- **`amhd-test-face-kernel`** (`tests/test_face_kernel.cpp`) compares `SolveFace`, `PhysicalFlux` and `SolveMovingWall` with an independent SI flux oracle. It covers, for HLL and HLLD:
  - consistency for equal states;
  - the Galilean and moving-face identity;
  - exact stationary and translating contacts;
  - an exact rotational discontinuity;
  - supersonic upwinding;
  - mirror symmetry;
  - moving-wall exact conditions;
  - the wall pressure against its closed form ($10^{-12}$);
  - first-order convergence of the wall overpressure as $w\to0$;
  - no tension on a receding wall (`wall.receding_never_tension`).

    The single-face HLL wall pressure at $w=a$ ($6p_0$ by closed form, against the exact $4.114p_0$) is printed as `DIAG`, not gated;
  - refusal of inadmissible input.

  It prints `PASS`, `FAIL` or `DIAG` lines with measured values and thresholds, and exits 1 on any `FAIL`.
- **`amhd-test-degeneracy`** (`tests/test_degeneracy.cpp`) is the §7 exercise for HLL and HLLD. It uses:
  - $a/v_A\in\{1,1\pm10^{-6}\}$;
  - $B_t/|B_n|\in\{0,10^{-8}\}$;
  - both polarities, and $u\in\{0,0.25v_A\}$;
  - equal states, which must give the physical flux within $10^{-12}$ flux units;
  - weak transverse waves, which must give finite, Lipschitz-bounded increments and positive $\rho,p$ after a two-cell update;
  - the hydrodynamic limit and a $\beta=10^{-4}$ state.

  The branch is checked against an independent prediction. An HLLD request answered by HLL is printed as "HLLD branch UNVERIFIED"; this is not a failure. The meridional replay and the §11 CT bound are printed as `SKIP` (part 2).
- **`amhd-test-solver-registry`** (`tests/test_solver_registry.cpp`) guards the extensible solver design ([Section 4.3.5](#435-face-solvers-amps_mhdface_solverhpp)):
  - the registry: the built-ins, the default, and refusal of null, malformed, over-long, duplicate and unknown names; an isolated registry does not leak into the global one;
  - the front end: refusal of a null solver (also by `PlanarColumn::Create`), and rejection of contract violations from deliberately broken solvers (NaN flux, unordered or non-finite speeds), with a solver's own error propagated unchanged;
  - extension: a Rusanov solver written in the test is registered at run time and compared on 400 random moving faces with an independent SI formula ($10^{-12}$ flux units), and used as a moving wall;
  - the generic contract on **every** registered solver: consistency ($10^{-12}$), mirror symmetry ($10^{-13}$), bitwise uniform preservation in the column (orders 1 and 2), and a magnetized shock tube that must close the ledger to $3\times10^{-12}$.
- **`amhd-test-flux-correction`** (`tests/test_flux_correction.cpp`) writes the `correction.*` rows ([Section 4.3.6](#436-stage-flux-corrections-amps_mhdflux_correctionhpp)):
  - the registry, the frozen parameter values and refused parameter sets;
  - the closed-form pieces against independent formulas;
  - nine layers that must be left bitwise unchanged, and the continuity of the weight;
  - bitwise inactivity on uniform flow, a contact, a resolved smooth compression and a shock formed from one;
  - Galilean invariance, mirror symmetry and conservation with the correction active;
  - a negative control: the start-up defect must be present without the correction and absent with it.
- **`amhd-startup-study`** (`tests/startup_study.cpp`) is a DIAGNOSTIC tool of the §10 repair investigation (REPAIR_INVESTIGATION.md). It writes no rows and is not registered in the test table.
  - It runs PMHD01, PMHD02 or PMHD03 with any registered scheme and traces the start-up emission: the excess of the discrete shock profile over the exact step, decomposed into a shift and the characteristic families; the emitted entropy content; and the peak and width of the wave.
  - It scores with the production §10 metric.
  - Usage: `amhd-startup-study --case PMHD01 --cells 6400 --scheme hlld2 --out DIR`; `DIR` must not exist.
  - It registers two study-only face solvers, `rusanov` and `noh-hll`/`noh-hlld` (Noh's artificial heat flux), through the public registry. They show how a solver is added from outside the library; they are not library solvers.
- **`amhd-test-config`** covers the parser grammar, ranges, unit-suffix rules, canonical output and digests. Its only `SKIP` is a locale probe.
- **`amhd-test-column`** writes the `column.*` rows. Among them:
  - `halving_retry` injects faults through `stage_fault` and checks halving and parent preservation;
  - `characteristic_projection` checks that a pure density perturbation projects onto the entropy family within $10^{-12}$ and that $B_n=0$ is irregular.
- **`amhd-planar-benchmark`** runs the §10 cases:
  - PMHD01 is the oblique fast shock (normal field 0.57 $B_*$), PMHD02 the perpendicular fast shock ($B_n=0$), PMHD03 the contact, and PMHD04 the refusal checks;
  - the exact shock states come from `Reference::SolveFastShock` through `FastShockOracle`;
  - the frozen §10 gates are applied unchanged: successive ratio < 0.95, finest L1 < 0.025, deep local < 0.015, midpoint ≤ 4 cells, contact pressure ≤ $5\times10^{-13}p_*$, closure ≤ $3\times10^{-12}$, boundary ≤ $3\times10^{-9}$;
  - `--expected-fail <row>[,<row>…]` changes only the exit status: 0 when exactly the listed rows are `FAIL`, 1 otherwise ([Section 7.3](#73-inventories-and-status-vocabulary)). The rows are scored and written as before;
  - the historical reproduction rows compare the deep local maxima with the published E1 values 0.0396833978 and 0.0165470622 within $2\times10^{-10}$ (DECISIONS item 9);
  - the `matrix` role saves:
    - profiles at 15, 45, 90, 135 and 180 s;
    - attempt and start-up logs;
    - a trajectory table with characteristic amplitudes.
- **`amhd-piston`** runs the piston roles:
  - **`sudden`:** speed and work within 1%, closure ≤ $3\times10^{-12}$ and boundary ≤ $3\times10^{-9}$, all on the finest grid. Wall heating is reported as `DIAGNOSTIC`.
  - **`ramp`:**
    - reads the reference ladder;
    - qualifies the reference uncertainty (local ≤ 0.0015, speed and work ≤ 0.1%, with decreasing successive changes); otherwise all driven rows are `SKIP`;
    - scores speed over 135–180 s and work over 0–180 s within 1%, including the uncertainty;
    - scores the local error on 6400 cells: error plus uncertainty < 0.015, with the mask fixed from the reference front.

  `uniform` checks bitwise invariance on the translating mesh.

  **`resolution-study`** is a diagnostic tool with no vote (DECISIONS item 20, term 3). It repeats the §9.3 local comparison with a free ambient sound speed, ramp time, end time, domain length, meshes and exclusion bands, against Lagrangian reference files of the same problem:

  ```text
  amhd-piston --group-dir DIR --group G --test-name N --role resolution-study --scheme hlld2
      --a1-m-s A --ramp-s T --t-end-s T --length-m L --cells N[,N...] --band-m B[,B...]
      --reference COARSE,FINE [--reference-dt FILE] [--profile-dir DIR] [--tag NAME]
  ```

  - Every row is `DIAGNOSTIC`. A mesh that cannot be scored gives `ERROR` rows, and a band that leaves no cell behind the shock gives `SKIP`.
  - The last `--reference` file is the comparison solution; the one before it gives the spatial uncertainty. `--reference-dt` adds the temporal term.
  - Each reference file must describe the same problem and end time, or the run is refused.
  - `--profile-dir` writes one table per mesh: the candidate, the reference and its uncertainty in every cell, in §10 scaled units.
  - With the §9.3 parameters it reproduces the frozen per-level values (0.0210766, 0.0130071, 0.00808046).

### 7.7 The receipt self-test

`general.receipt_self_test` runs:

```text
amhd-receipt --self-test --scratch <build>/results/receipt-self-test/current
```

It first archives the scratch directory as a new run, then builds synthetic group directories `case0` … `case15` and checks that the checker:

1. accepts a complete set;
2. rejects an omitted deep-mesh row;
3. rejects a stale successful receipt (old token);
4. rejects a rebuilt executable (digest mismatch);
5. rejects a FAIL row;
6. rejects a blocked (SKIP) row;
7. rejects a duplicated row;
8. rejects an unexpected row;
9. rejects missing diagnostics under a prefix;
10. accepts an accepted limitation whose row is `FAIL`, and reports it as one limitation;
11. rejects an accepted limitation whose row passes, is missing, is blocked (`SKIP`) or is `ERROR`;
12. rejects a failed mandatory row even when the limitation is as recorded;
13. refuses malformed `LIMITATION` lines.

It prints one `PASS`/`FAIL` line per case and `SELF-TEST PASS` or `SELF-TEST FAIL`, and exits 0 or 1. It exercises only the checker's infrastructure on synthetic rows; it is not physics evidence.

`amhd-receipt` also has a wrap mode, used for the unit tests:

```text
amhd-receipt --wrap NAME --group-dir DIR --group G -- CMD [ARGS...]
```

It writes one row `NAME`. Exit 0 gives `PASS`, exit 1 gives `FAIL`, and any other exit code or a signal gives `ERROR`. The row records the wrapped executable's path and SHA-256. The command returns 0, 1 or 2 correspondingly.

### 7.8 The reference ladder fixture

The §9.3 driven rows need the independent Lagrangian reference at four levels:

| Intervals per $2\times10^9$ m | dt factor |
|---|---|
| 25,600 | 1 |
| 51,200 | 1 |
| 102,400 | 1 |
| 102,400 | 0.5 |

The four tests `planar-release.lagrangian_reference_<L>_dt<F>` set up the fixture `amhd_lagrangian_reference`. Their time limits are 1,800, 3,600, 14,400 and 28,800 s. Each runs `tests/run_lagrangian_reference.sh`, which:

1. renames an existing `ramp_<L>_dt<F>.txt` in `<build>/results/lagrangian-reference/` to `….previous-<timestamp>`, and a leftover `….partial` to `….interrupted-<timestamp>` (never deletes either);
2. runs `amhd-lagrangian-piston --intervals-per-2e9 L --dt-factor F --ramp-s 40 --t-end 180 --output <file>.partial`;
3. renames the result to its final name on success.

A fifth setup test, `planar-release.lagrangian_sudden_verification` (row `lagrangian_sudden_verification`), implements §9.3 item 1. It runs `tests/verify_lagrangian_sudden.sh`, which:

1. runs the reference with a sudden start at 25,600 intervals;
2. checks the run with `amhd-reference-check-piston --mode sudden`: front speed within 0.1% of $M a_1$, wall work within 0.1% of $p_2 U t$, budgets, geometry and causal buffer;
3. only on success, writes `sudden_25600.verified` containing the SHA-256 of the verified file.

`qualification.piston_ramp_shock_layer` reads the same files but does **not** need the fixture. Needing it would make a run of the group `qualification` start a new `planar-release` run and archive its results.

`planar-release.piston_ramp` needs both `amhd_planar-release` and `amhd_lagrangian_reference`. It first checks that the marker exists and matches the sudden-start file present. If not, `hlld2.piston_ramp.reference` and every driven row are `SKIP`. It then reads the four ramp files and their metadata (`front_180_m`, `front_speed_135_180_m_s`, `wall_work_J_m2`, `far_buffer_m`).

The reference's own tests are entries of the test table, in two groups (until the retirement of CMake they came from `reference/CMakeLists.txt`, which also allowed a standalone build of the reference):

| Group | Tests |
|---|---|
| `reference` | Unit tests `amhd_reference.{planar_jump, leading_front, gas_riemann}` (also wrapped as `general` rows, above). |
| `reference` | Program-contract refusals (`piston_refuses_short_domain`, `piston_refuses_overwrite` with its `piston_coarse_result` fixture). |
| `reference` | `piston_{sudden,ramp}_25600.{run,check}`: the analytic sudden-start check, and the ramp wall position $x_w(180)=224$ Mm via `amhd-reference-check-piston`. |
| `reference-ladder` | `piston_ramp_{51200, 102400, 25600_dt05, 102400_dt05}` and `piston_sudden_102400`, `.run`/`.check`. |

These tests write into `reference/reference_runs/` of the build tree and use `--overwrite`. They write no rows and are outside every receipt. The files used by the §9.3 rows are the separate fixture files in `results/lagrangian-reference/`. See `reference/README.md` for the reference's equations, CLI, output schema and limits.

### 7.9 The review script

`tests/run_review.sh` is the part-1 form of the E2 automation contract. Run it from the AMPS root:

```bash
sh src/models/axisymmetric_mhd/tests/run_review.sh        # AMHD_JOBS=N sets the parallelism (default 2)
```

It:

1. creates a new job directory `test_output/axisymmetric_mhd/amhd-review.XXXXXXXX`;
2. records the source revision, the dirty-diff and library digests, the digests of the runner and of the test table, and the compiler and make versions;
3. compiles the runner into the job directory, performs a Release build with the library's makefile and runs all four groups with the runner. Every group runs even if an earlier one fails, and the exit codes are recorded;
4. runs `amhd-run` on the three example decks, and the fast-shock deck again with `flux_correction=none`;
5. checks that a part-2 deck (`problem=solar-cap-1`) is refused with exit 2;
6. repeats the deep rows of `hlld2` and of `hlld2+shock-layer` on the same binary and compares them with the group rows;
7. performs a `no-sun` build (`AMHD_SOLAR=0`) and runs `general` and `planar-release`;
8. performs a sanitizer Debug build and runs `general` and `bounded`.

The summary lines go to `review.log`; each group's runner output goes to `<build>/runner-<group>.log`. Nothing is overwritten. Until DECISIONS item 59 the script used CMake and CTest; that form can be read in commit `09aa002`, and the runs of record made with it are reproduced by the make form (DECISIONS item 60).

### 7.10 The test table and the runner

The library's makefile ([Section 2.9](#29-the-makefile-goals-build-tree-and-rules)) runs no test. Two files run the tests. They were added in step N2 of the nightly-test proposal (DECISIONS items 52 and 53), beside CMake and CTest, and have been the only way to run the tests since the retirement of CMake (DECISIONS items 59 and 60).

| File | What it is |
|---|---|
| `tests/test_table.txt` | The list of the tests. For each test it holds the group, the working directory, the time limit, the fixtures, the predecessors and the command. Its header describes the form. |
| `test/srcAxisymmetricMHD/main.cpp` | The runner. It lies in AMPS, outside the library, and is the executable `amps` of the AMPS test application `test/axisymmetric-mhd` ([Section 7.11](#711-the-tests-as-an-amps-test-application)). It reads the table and the record of a make build, and starts each selected test as a process of its own. It holds no solver code and uses nothing of AMPS. |

**What they are for, and what they are not.**

- The table holds 208 tests in the default build, 222 with `AMHD_MPI=1`, 127 without the solar part and 201 in a Debug build. The groups `parallel` and `parallel-mpi` were added in step MP4 of the parallelization proposal ([Section 7.13](#713-the-groups-parallel-and-parallel-mpi)). The other 199 are those of the former CMake build: when the table was made, the group, working directory, time limit, fixtures, predecessors and command of each test were those of CTest, and they were checked against CTest's own lists (DECISIONS items 53 and 59).
- The table defines no test, row, gate or inventory. The test programs write their rows, and `amhd-receipt` judges a group against `tests/expected/` ([Section 7.2](#72-begin-and-receipt-fixtures)).
- The table also names the tiers of the AMPS nightly routine: which groups and tests run, in which steps ([Section 7.12](#712-the-nightly-tiers)). A tier line selects tests; it defines none.
- A new or changed test is made in the test program and in the table ([Section 8.4](#84-adding-verification-rows)).
- The formal scripts (`run_review.sh`, `run_stage_a.sh`, `run_stage_b.sh`) build with the library's makefile and run the groups with the runner. Their development runs of 27 and 28 December 2026 reproduce the runs of record that were made with CMake and CTest (DECISIONS item 60).
- The runner can be compiled by hand, as below, or built by AMPS as a test application ([Section 7.11](#711-the-tests-as-an-amps-test-application)). The runner is the same.

**Use.** From the AMPS root:

```bash
BUILD=/a/directory/outside/the/library
make -f src/models/axisymmetric_mhd/makefile AMHD_BUILD=$BUILD -j 4
c++ -std=c++17 -O2 -o $BUILD.amps test/srcAxisymmetricMHD/main.cpp    # the runner

$BUILD.amps --build $BUILD --list                          # the tests of this build
$BUILD.amps --build $BUILD --group general --jobs 2        # one group
$BUILD.amps --build $BUILD --test meridian.kernel --output-on-failure
```

| Option | Meaning |
|---|---|
| `--build DIR` | A build tree made by the library's makefile. Default: `build/main/axisymmetric_mhd` below the current directory, the tree that `make amps` of the test application makes ([Section 7.11](#711-the-tests-as-an-amps-test-application)), when it exists; otherwise required. |
| `--source DIR` | The library. Default: the line `library:` of the build's record. |
| `--table FILE` | Default: `<source>/tests/test_table.txt`. |
| `--record FILE` | The build's record. Default: `<build>/identity/build_config.txt`. |
| `--set NAME=VALUE` | Gives a variable of the table another value. The table declares `make` (default `make`), `nm` (default `nm`), `campaign_cores` (default `0`: the processors of the cap campaign, [Section 12.12](#1212-verification-the-group-solar)) and `launcher` (default `mpirun`: the program that starts several processes, [Section 7.13](#713-the-groups-parallel-and-parallel-mpi)). A name that the table does not declare is refused. May be repeated. |
| `--group NAME` | Selects every test of this group. The name is exact; it is not a pattern (as it was with `ctest -L`). May be repeated. |
| `--test NAME` | Selects this test. May be repeated. Without `--group`, `--test` and `--tier` every test is selected. |
| `--tier NAME` | Runs the steps of this tier of the table one after another ([Section 7.12](#712-the-nightly-tiers)). Not together with `--group` or `--test`. |
| `--jobs N` | Runs up to N tests at a time. Default 1. A test with the key `processes` counts as that many tests. |
| `--out DIR` | Where the run directory is made. Default: `<build>/runner`. |
| `--results FILE` | Writes the rows that the AMPS nightly routine reads into FILE, when the run has ended ([Section 7.12](#712-the-nightly-tiers)). The file must not exist; it is never replaced. |
| `--results-label NAME` | Puts `NAME/` in front of every test name of the file of `--results`. Only with `--results`. |
| `--output-on-failure` | Prints the end of the log of a test that did not pass. |
| `--list`, `--list-json` | Print the selected tests and run nothing: in the form of `ctest -N`, or with every property as JSON. With `--tier`, a line `Step <name>:` stands before the tests of each step, and the JSON names the tier and the step of each test. Without `--tier` the form is that of step N2; since step MP4 the JSON also has the property `processes` of each test. |

**How a test is run.** Each rule is the one CTest applied to the same property, so that the runner reproduces the results of the CMake build.

| Table key | CTest property | Rule |
|---|---|---|
| `group` | `LABELS` | The group of the test. |
| `dir`, `run`, `args` | `WORKING_DIRECTORY` and the command | The command is started in this directory, directly and without a shell. Its standard input is empty. |
| `limit` | `TIMEOUT` | Seconds. A test over its limit is asked to end and, if it has not ended 10 s later, ended by force, together with the processes it started. Its status is `TIMEOUT`. `none` means 10,000,000 s, the value CTest uses for a test without a limit. |
| `sets-up`, `needs`, `cleans-up` | `FIXTURES_SETUP`, `FIXTURES_REQUIRED`, `FIXTURES_CLEANUP` | A test that needs a fixture brings the tests that set it up and clean it up into the run. It starts only after every setup test has passed; if one did not pass, the test is `NOT RUN`. A cleanup test starts after every test that sets up or needs the fixture has ended, and it always runs. |
| `after` | `DEPENDS` | The test starts after the named tests have ended, whatever their result. |
| `alone` | `RUN_SERIAL` | The test runs while no other test runs. |
| `processes` | `PROCESSORS` | How many of the places of `--jobs` the test takes while it runs, from 1 to 1024; default 1. It starts when so many are free. A test that needs more than `--jobs` starts when nothing else runs, and nothing starts beside it. While a ready test waits for places, no test behind it in the table is started; this last rule is the runner's own, not CTest's. A ready test with `alone` goes first, also before a waiting one. The runner counts only; it does not check how many processes the test starts. |
| `exit` | none: CTest requires 0 | The exit status the test must end with. Default 0. `any`: the status is not judged. |
| `output-has` | `PASS_REGULAR_EXPRESSION` | A text that the output must hold. It is a plain text, not a pattern. |
| `only`, `[condition]` | `if()` in the former CMake files | The test, or the line, exists only in a build for which the condition holds. The conditions use the build's record: `solar`, `build_type`, `sanitize`, `mpi`. |
| `directory`, before the first test | `file(MAKE_DIRECTORY ...)` when a build is configured | A directory that the tests write into. The runner makes it, with its parents, before it starts the first test of a run. It must lie below the build directory. The runner makes none when it only lists. |

The table names three such directories, all of the reference programs: `reference/reference_runs`, `reference/cylindrical/cylindrical_runs` and, only in a build with the solar part, `reference/radial/radial_test_scratch`. A make build does not have them; the CMake build made them when it configured a build.

A test is `PASSED` only when it ended by itself within its limit, with the required exit status, and its output holds the required text. Selecting one member of a group brings the group's `begin` and `receipt`, as `ctest -R` did; the receipt then fails because the other rows are missing ([Section 7.5](#75-running-the-groups)).

**Records.** Each call makes a new directory `<out>/run-<UTC time>-<process id>/` and overwrites nothing.

| File | Contents |
|---|---|
| `logs/<test>.log` | Standard output and standard error of the test. For a test with `output-has` the standard error is in `logs/<test>.stderr.log`. |
| `tests.tsv` | One line per test, written when the test ends: sequence, name, group, status, detail, exit status, seconds, log. |
| `summary.txt` | The command, the table, the build, the times, the counts and the result; with `--tier`, the tier and the number of tests of each step; with `--results`, how many rows were written into which file. |

The rows and receipts of the groups are where the test programs write them: `<build>/results/<group>/current/` ([Section 7.4](#74-row-fields-and-where-results-go)).

**Exit status.**

| Status | Meaning |
|---|---|
| 0 | Every test of the run passed. |
| 1 | At least one test is `FAILED`, `TIMEOUT`, `NOT RUN` or `INTERRUPTED`. |
| 2 | The command line, the table or the build's record cannot be used, or the file of `--results` exists already or cannot be made. No test was started. Also: the file of `--results` could not be written when the run had ended. |
| 3 | No test was selected, also when a tier has no step in this build. |

**Tests that the table runs differently from CTest.** CTest ran 17 tests through CMake scripts and let two tests call CMake. For these 19 tests the table names another command. The checks are the same. The CMake scripts and the two scripts that called CMake were removed with the CMake build (DECISIONS item 59); they can be read in commit `09aa002`.

| Tests | Under CTest | In the table |
|---|---|---|
| `general.no_amps_placeholders` | `cmake/CheckPlaceholders.cmake` | `tests/check_placeholders.sh` |
| The four `planar-release.lagrangian_reference_*` | `cmake/RunLagrangianReference.cmake` | `tests/run_lagrangian_reference.sh` |
| The ten `amhd_reference_cylindrical.cli_*` | `reference/cylindrical/tests/expect_exit.cmake` | The command itself, with `exit` and `output-has` |
| `archive.reader_independence` | `archive/cmake/CheckReaderIndependence.cmake` | `archive/tests/check_reader_independence.sh` |
| `archive.source_hygiene` | `archive/cmake/CheckSources.cmake` | `archive/tests/check_sources.sh` |
| `meridian.ring_solar_off_build` | `tests/ring_solar_off_digest.sh`, which calls CMake | `tests/ring_solar_off_digest_make.sh`, which calls the library's makefile |
| `solar.scope_solar_off_build` | `tests/scope_solar_off_build.sh`, which calls CMake and CTest | `tests/scope_solar_off_build_make.sh`, which calls the library's makefile and the runner |

The shell scripts differ from the former CMake scripts in these points. The head of each script lists them in full.

- *Two scripts are stricter.* `check_placeholders.sh` and `check_sources.sh` find a placeholder token that follows a NUL byte in a file; the CMake scripts read a file only up to its first NUL byte. `check_placeholders.sh` refuses a directory that does not exist; the CMake script passes it with "0 files".
- *A check that was not performed ends with status 2.* The CMake scripts end with 1 for every error.
- *`check_sources.sh` writes the problems of one file on one line.* The CMake script writes the second and later problems on lines of their own.
- *`check_reader_independence.sh` also takes a program name without a path for `nm`* and looks it up in `PATH`.

Two tests are judged by their output alone, in the table as they were under CTest: `amhd_reference.piston_refuses_short_domain` and `amhd_reference.piston_refuses_overwrite` have `exit any`. Eighteen tests have no time limit of their own (`limit none`): the `begin` and `receipt` tests of eight groups, `general.receipt_self_test` and `general.no_amps_placeholders`.

**Failure behaviour.** Nothing is guessed. The runner stops with status 2, before any test is started, for an unknown key, an unknown name in braces or in a condition, a test named twice, a key given twice, a fixture that no test sets up or cleans up, a predecessor that the table does not hold, a `directory` line that names a place outside the build tree, a directory of such a line that cannot be made, and a wrong `tier` line ([Section 7.12](#712-the-nightly-tiers)). A program or working directory that does not exist is a `FAILED` test, never a pass. On an interrupt, a termination or a hang-up signal the running tests are stopped, no test is started any more (with `--tier`, the tests of the later steps are `NOT RUN`), the records and the file of `--results` are written and the status is 1. A signal that was ignored when the runner was started stays ignored.

**Agreement with CTest.** Checked in three steps; each is development evidence, not a formal run.

- *27 December 2026, step N2 (DECISIONS item 53).* In five builds the runner listed the same tests as CTest, with the same properties and the same command for every test. On a fresh make build, beside CTest on the same programs, the groups `general`, `bounded`, `archive`, `analysis`, `run2d` and `reference` gave the same verdict for every test, and `general` and `bounded` gave the same 103 rows as the CMake build.
- *27 December 2026, step N3 (DECISIONS item 55).* The trial of [Section 7.11](#711-the-tests-as-an-amps-test-application) ran 186 of the 199 tests.
- *27 and 28 December 2026, step N6 (DECISIONS item 60).* The three formal scripts, in their make form, ran every group, all 199 tests, and reproduced the runs of record of part 1, stage A and stage B. The only differences are rows that measure the speed or the memory of a run, and rows and tests that are newer than the run of record.

### 7.11 The tests as an AMPS test application

The tests can be built the way every AMPS test application is built: configured with `Config.pl` and compiled and linked with `make`. This is step N3 of the nightly-test proposal (DECISIONS items 54 and 55). It needs no CMake; the build was checked again after the removal of the CMake files (DECISIONS item 60).

**The files.** They lie in AMPS, outside the library. The first three are new in step N3, the last in step N4.

| File | What it is |
|---|---|
| `input/test/axisymmetric-mhd.input` | The input file of the application `test/axisymmetric-mhd`. Its settings are those of `input/test/cell-measure.input`, an application that the nightly builds; only the project directory differs. The application uses nothing that these settings select. They are there because the AMPS core is compiled for every application. |
| `test/srcAxisymmetricMHD/makefile` | The application's makefile, with the two targets that the AMPS makefile calls. `lib` makes `mainlib.a` and also runs the library's makefile ([Section 2.9](#29-the-makefile-goals-build-tree-and-rules)). `amps` makes `main.a` from the runner. Two more goals, `mhd-library-no-sun` and `mhd-library-sanitize`, make the other two variants of the library for the nightly script (step N4). |
| `test/srcAxisymmetricMHD/main_lib.cpp` | One variable and nothing else, so that the archive `mainlib.a` exists. |
| `test/srcAxisymmetricMHD/main.cpp` | The runner of [Section 7.10](#710-the-test-table-and-the-runner). |
| `test/srcAxisymmetricMHD/nightly.sh` | What the AMPS nightly routine runs after `make amps` ([Section 7.12](#712-the-nightly-tiers)). |

**Building.** From the AMPS root of a checkout that is installed (`./Config.pl -install ...` and `make share_lib`, as for every application):

```bash
./Config.pl -application=test/axisymmetric-mhd -spice-path=nospice -spice-kernels=nospice
make -j 4 amps
```

> **Caution.** `Config.pl -application=...` and `make amps` replace the application that the checkout is configured for: the files `.amps.conf` and `Makefile.local`, the directory `build/` and the executable `amps`. This is so for every AMPS application. Use a checkout or a copy that is kept for tests, as the nightly routine does.

**What the build does.**

- The AMPS configuration makes `build/` anew and copies `test/srcAxisymmetricMHD/` to `build/main/`. The AMPS makefile compiles the AMPS core and runs `make` in `build/main/`, as for every application.
- The target `lib` runs the library's own makefile. The sources are compiled where they are, in `src/models/axisymmetric_mhd`. The copy of the library that the AMPS configuration puts into `build/models/axisymmetric_mhd` is not compiled: the AMPS macro checker rewrites files of that copy.
- The build tree of the library is `build/main/axisymmetric_mhd`. It holds the 89 programs of the default build and the build's record.
- The compiler is that of the AMPS configuration (`COMPILE.mpicxx` of `Makefile.conf`; `mpicxx` on the development machine). The flags are the library's own fixed set ([Section 2.9](#29-the-makefile-goals-build-tree-and-rules)). No compile option of the application reaches the library. The build tree and the compiler cannot be changed from the command line of `make`.
- `make amps` makes only the default build: with the solar part, Release, no sanitizers. After it, `make -C build/main mhd-library-no-sun` makes the build without the solar part in `build/main/axisymmetric_mhd_no_sun` (`AMHD_SOLAR=0`), and `make -C build/main mhd-library-sanitize` the build with the sanitizers in `build/main/axisymmetric_mhd_sanitize` (`AMHD_BUILD_TYPE=Debug AMHD_SANITIZE=1`), each with the same compiler. The library's makefile can also be called directly ([Section 2.9](#29-the-makefile-goals-build-tree-and-rules)).
- `amps` is linked by the AMPS makefile from `build/main/main.a` and `build/libAMPS.a`. It is the runner: it holds no solver code, calls nothing of the AMPS core, and needs no MPI start program.

**Running.** From the AMPS root. The options are those of [Section 7.10](#710-the-test-table-and-the-runner); without `--build` the runner uses `build/main/axisymmetric_mhd`.

```bash
./amps --list
./amps --group general --jobs 4
./amps --group meridian --jobs 4 --output-on-failure
./amps --build build/main/axisymmetric_mhd_no_sun --list     # after make -C build/main mhd-library-no-sun
```

The rows and the receipt of a group are in `build/main/axisymmetric_mhd/results/<group>/current/`, and the runner's records in `build/main/axisymmetric_mhd/runner/`. `make amps` makes `build/` anew, so results that are to be kept must be copied out first.

**Failure behaviour.**

- If the library is not at `src/models/axisymmetric_mhd` beside the application, `make` stops in `build/main` with a message that names the place. Nothing is built.
- If the library's build fails, for example by a warning, which is an error there, the target `lib` fails and `mainlib.a` is not made. The AMPS makefile then stops before the link. It removes an older `amps` only after this point, so an executable left by an earlier build may still be there: check the exit status of `make`, not the presence of `amps`.
- The runner's own failure behaviour is that of [Section 7.10](#710-the-test-table-and-the-runner).

**Agreement with the formal jobs.** Checked on 27 December 2026 on the development machine, in a copy of the checkout (DECISIONS item 55). It is development evidence, not a formal run, and gives no receipt of record.

- *The build.* Every command ended with status 0 and without a warning. The library's source directory was unchanged by the build. A second build with other link options of the top `Makefile` gave a byte-identical `amps`.
- *The list.* 199 tests, equal in every property to the list of [Section 7.10](#710-the-test-table-and-the-runner).
- *The verdicts.* 186 of the 199 tests ran. Each has the verdict that the CTest log of the formal job has: 185 passed, and the receipt of `solar` failed, as it must when part of the group is run.
- *The rows.* The 321 rows of part 1 and the 92 rows of `meridian` are equal to those of the formal jobs in status, measured value, unit, threshold and comparison. The receipts have the same status lines, and the rows recorded as FAIL are FAIL again. Of the 89 rows of the short solar tests, 86 are equal.
- *Three rows differ:* `cap.pilot.cell_steps_per_second`, `cap.pilot.peak_resident_GiB` and `cap.pilot.projected_core_hours`. They measure the speed and the memory of the run, not the solution. They are DIAGNOSTIC rows without a threshold, and they differ between any two runs.
- *Not run in that trial:* 13 tests of `solar`. Five are newer than the run of record and have no formal rows. Seven take 900 s or more each, about 23 hours together. One waits for four of those. All 13 ran in the development run of the stage B script of step N6 (DECISIONS item 60).

**The nightly.** Step N4 adds two things ([Section 7.12](#712-the-nightly-tiers)): the Table test `test/axisymmetric-mhd` in `MakefileTest/Table`, which builds this application, runs the group `bounded` and checks its receipt, and the entry `model-axisymmetric-mhd` in `utility/nightly/runners.json`, which builds the application and runs `nightly.sh` for the other tests. The formal scripts compile the runner into their job directory and call the library's makefile directly; they do not configure AMPS, because that would replace the application of the checkout.

### 7.12 The nightly tiers

The AMPS nightly routine (`utility/nightly/`) can build the test application of [Section 7.11](#711-the-tests-as-an-amps-test-application) and run part of the tests every night. This is step N4 of the nightly-test proposal (DECISIONS items 61 and 62). It has two parts, both in the family `model-axisymmetric-mhd`:

- the Table test `test/axisymmetric-mhd` in `MakefileTest/Table`. It runs the group `bounded` and is the worked example of building, running and checking the library as a Table test (below);
- the command runner `model-axisymmetric-mhd` in `utility/nightly/runners.json`. It runs everything else.

The routine takes the Table and its list of runners from the branch on GitHub, so both take effect only the night after they are pushed (step N5, the owner's).

**What runs.** The tiers T0 to T3b of the proposal:

| Tier | Where | What |
|---|---|---|
| T0 | `nightly.sh` | The three builds: the default build (`make amps`), the build without the solar part and the build with the sanitizers. On the sanitizer build, the runner's tier `nightly-sanitizer`: the groups `general` and `bounded`, 26 tests. |
| T1 | Table test `test/axisymmetric-mhd` | `bounded`, on its own default build. |
| T1 | tier `nightly`, steps 1 to 4 | `general`, `archive`, `run2d`, `analysis`. |
| T2 | tier `nightly`, steps 5 to 8 | `reference`, `reference-ladder`, `planar-release`, `qualification`. |
| T3 | tier `nightly`, step 9 | `meridian`. |
| T3b | tier `nightly`, step 10 (`solar-short`) | 35 short solar tests, with `solar.begin`; not the receipt of `solar`. |

On the default build the tier `nightly` holds 174 tests: nine groups whole, 138 tests, and the 36 of T3b. The twelve tests of `bounded` run in the Table test instead, so that every test runs once a night on a default build. Each group runs with its `begin` and `receipt`, and the groups run one after another in the order of the formal scripts. `qualification` reads the Lagrangian reference that `planar-release` writes, and `meridian.ring` needs the cylindrical ladder of `reference-ladder`; each of these tests runs once.

*Why T3b runs without the receipt.* The receipt of `solar` judges the whole group against `tests/expected/solar.txt`, and fails when part of the group is run ([Section 7.5](#75-running-the-groups)). So the short solar tests run each night with their own verdicts and the counts of their rows, but their rows are not compared with the inventory that night. The long solar tests and the receipt stay with the formal script `run_stage_b.sh`.

*Which solar tests are short.* By the proposal's rule: the solar tests under 15 minutes each that need the output of no test left out. The time of a test is its time in the run of record of stage B, or, for a test newer than the record, in the development run of step N6. Left out are the receipt, the campaign step and its scorer, the eight tests of 15 minutes or more, and `pulse-difference` and `wall-order`, which read the output of tests left out. The list is fixed in DECISIONS item 61 and is not changed after a nightly result.

**The Table test `test/axisymmetric-mhd`.** Its block at the end of `MakefileTest/Table` has the four stages of every Table test, each written out. The nightly's legacy runner compiles all Table tests first and runs them afterwards, so the rundir stage moves everything the run needs out of `build/`.

| Stage | What it does |
|---|---|
| compile | `./Config.pl -application=test/axisymmetric-mhd -spice-path=nospice -spice-kernels=nospice`, then `make -j$(TESTCOMPILEJOBS) amps` (4 jobs when the variable is not set): the AMPS core, the runner `amps` and, through the application's makefile, the library in `build/main/axisymmetric_mhd`. |
| rundir | Moves `amps` and `build/main/axisymmetric_mhd` into `run_test_axisymmetric-mhd/`. No program of the build tree holds its own path, so the moved tree runs as it is. |
| run | `./amps --build axisymmetric_mhd --group bounded --jobs 1 --out runner`, about 20 s. The output goes to `amps.log`, the exit status to `exit.status`. |
| check | The analysis: the runner's exit status, and the receipt `axisymmetric_mhd/results/bounded/current/receipt.txt`, which judged all 65 rows against `tests/expected/bounded.txt`. The result file `test_axisymmetric-mhd.diff` stays empty, which is PASS, only when the runner ended with 0 and the receipt reads `RECEIPT PASS`. Otherwise it holds the findings: the runner's status, the tests that did not pass, and the receipt. |

By hand, from the AMPS root of an installed copy kept for tests:

```bash
make test_axisymmetric-mhd                    # the four stages one after another
make test_axisymmetric-mhd_check              # the check again, on the outputs of the last run
```

**Tier lines in the test table.** They stand before the first test, as `variable` and `directory` lines do, and may carry a condition:

```text
tier nightly general group general
[solar=1] tier nightly solar-short tests solar.quiet-preserved
[solar=1] tier nightly solar-short without-cleanup amhd_solar
tier nightly-sanitizer general group general
```

- A line `tier <tier> <step> group <group>` adds a group to a step; `tests <test> ...` adds tests; `without-cleanup <fixture> ...` keeps the cleanup tests of a fixture out of the step, unless the step names them (the rule of CTest's option `-FC`).
- `amps --tier <tier>` runs the steps one after another, in the order of their first line. A step starts when every test of the step before it has ended. Within a step the rules of [Section 7.10](#710-the-test-table-and-the-runner) hold: a step brings the tests that set up and clean up the fixtures its tests need.
- A test runs at most once in a run of a tier. A later step that would bring a test again uses the result the test already has: a test that needs a fixture whose setup failed in an earlier step is `NOT RUN`.
- Every name is checked when the table is read. A group without a test in this build, a test of another build named without a condition, an unknown fixture, a step without a group or test, and a test that two steps select stop the runner with status 2 before any test starts. A tier whose lines all belong to other builds selects nothing (status 3).

**The rows the nightly reads.** `amps --results FILE` writes one JSON object a line, in the form the nightly's reader `amps-results` reads. `nightly.sh` joins the rows of its steps into one file.

| Row | Status and reason |
|---|---|
| `axisymmetric-mhd` (the Table test) | PASS when its result file is empty. Otherwise FAILED, with the stage that did not finish or the findings of the check stage. |
| `<test>`, one per test of the runner's run | PASS when the test passed, otherwise FAILED. A test over its time limit, ended by a signal, not started, not run or interrupted has the stage `run` and a reason that begins with "error:"; a wrong exit status or a missing text has the stage `check`. A test `<group>.<x>` that wrote `results/<group>/current/rows/<x>.jsonl` carries the counts of that file: `cases_total`, the rows that are not DIAGNOSTIC, and `cases_failed`, those that are FAIL or ERROR. The runner judges nothing by these counts. |
| `<group>: <row>`, one per row that an inventory records as FAIL | Written for each group whose receipt this run wrote. FAILED, with the reason "accepted limitation, recorded as FAIL" or "the inventory requires FAIL" and the inventory's file and line, when the row is FAIL, as recorded. PASS when the row is PASS; the reason says it was recorded as FAIL, and the receipt then fails. FAILED, with "error:", when the row is missing, written twice, or cannot be read. |
| `build.default`, `build.no-sun`, `build.sanitize` | PASS, or FAILED with the stage `build` and the status of `make`. |
| `sanitize/<test>`, `sanitize/<group>: <row>` | The rows of the sanitizer build (`--results-label sanitize`). |
| `tier.nightly`, `sanitize/tier.nightly-sanitizer`, `nightly.sh: stopped` | Only when something stopped a step: the runner could not write its rows, the sanitizer build failed, or the script was told to stop. FAILED, with "error:". |

Twelve rows are FAILED every night by decision (NT-05): two `<row> LIMITATION` lines of `tests/expected/planar-release.txt`, six of `tests/expected/meridian.txt`, and four `<row> FAIL` lines of `tests/expected/qualification.txt`. They are the accepted limitations and required failures of part 1 and stage A, not regressions. A change shows as a test that is FAILED, a receipt that fails, or one of the twelve rows that turns PASS.

**The script and the entry.**

| Item | Value |
|---|---|
| Entry | `model-axisymmetric-mhd`, the last of `utility/nightly/runners.json`; family `model-axisymmetric-mhd` in the group `legacy` of `families.json`, which a family with a Table test must belong to. |
| Prepare | `./Config.pl -application=test/axisymmetric-mhd -spice-path=nospice -spice-kernels=nospice`, then `make -j4 amps`. |
| Command | `/bin/sh test/srcAxisymmetricMHD/nightly.sh {out}/run 4`. |
| Tests at a time | 4 (NT-09). |
| Time limit | 240 minutes, counted by the nightly from the start of the runner, the configuration of its workspace included. |
| Disk | The nightly keeps the workspace of a runner with a FAILED row until the next night. With the twelve rows above, that is every night: about 3 GB, the sanitizer build 1.9 GB of it. |

The script refuses an output directory that is not empty, and a start outside the AMPS root or before the prepare commands (status 2). A step that fails does not stop the later steps, except that the sanitizer tier needs the sanitizer build. At the time limit the nightly sends an interrupt to the runner's process group: the step that runs ends, the runner writes the rows of the tests that ended, the script starts nothing more, joins the rows and ends with status 1. It ends with status 0 only when every `make` and every run of the runner ended with 0.

**By hand.** From the AMPS root of a checkout or copy kept for tests ([Section 7.11](#711-the-tests-as-an-amps-test-application)):

```bash
./Config.pl -application=test/axisymmetric-mhd -spice-path=nospice -spice-kernels=nospice
make -j 4 amps
./amps --tier nightly --list                                  # the steps and their tests
sh test/srcAxisymmetricMHD/nightly.sh /a/new/directory 4      # what the nightly runs
```

**The trial of step N4** (28 December 2026, in a fresh copy of the checkout, with the configuration of the nightly on passion; DECISIONS item 62). It is development evidence, not a formal run.

- *The entry,* as it stood before `bounded` moved to the Table: every configuration, prepare and script step ended with status 0. The nightly's reader took all 227 rows, each test name once: 215 PASS and the 12 recorded rows FAILED, with their inventory lines. All 186 tests of the tier `nightly` and the 26 of `nightly-sanitizer` passed, each with the verdict of the development runs of step N6. The rows of `general`, `bounded`, `planar-release`, `qualification` and `meridian`, on both builds where they ran, equal those runs in every required field. Of the 93 rows of the short solar tests, 90 are equal. The three pilot rows that measure speed and memory differ, as stated in advance. The whole run took 150 of its 240 minutes; `meridian.torsional` alone took 85 minutes.
- *The Table test:* see DECISIONS item 62 for its stage-by-stage trial.

**What it is not.** A night's rows are development evidence, as the runs of [Section 7.11](#711-the-tests-as-an-amps-test-application) are. They give no receipt of record and qualify nothing. The tier lines and the script change no test, row, gate, threshold or inventory.

### 7.13 The groups `parallel` and `parallel-mpi`

**EXPERIMENTAL.** The two groups test one statement: a mesh that is cut into pieces gives the state of the solver in one piece, bit for bit ([Section 11.5](#115-amps_mhdmeridian_solverhpp-the-update)). `parallel` holds all pieces in one process. `parallel-mpi` puts them on 1 to 4 MPI processes, and compares the program `amhd-run` on several processes with the same program on one. Step MP4 of [PARALLELIZATION_PROPOSAL_v1.md](PARALLELIZATION_PROPOSAL_v1.md) added them. Every row, with its gate, its case, its grids and its witness, is defined in [PARALLEL_TEST_PROPOSAL_v1.md](PARALLEL_TEST_PROPOSAL_v1.md), which the owner approved before the programs were written (DECISIONS items 82 and 83). Seven changes, PT-08 to PT-14, followed after the first runs and are defined in DECISIONS items 84 and 85. The groups have 67 and 74 rows. These records are the authority; this section only says how to use the groups.

**What they are not.** They say nothing about the physics: they compare the solver with itself, and the groups `meridian` and `solar` judge the solver in one piece. They are in no tier of the nightly routine. Runs on several pieces or processes stay development evidence.

**Run.** Both groups need the solar part; `parallel-mpi` also needs `AMHD_MPI=1`.

```bash
make -f src/models/axisymmetric_mhd/makefile AMHD_BUILD=$BUILD AMHD_MPI=1 -j 4
$BUILD.amps --build $BUILD --group parallel --jobs 4 --output-on-failure
$BUILD.amps --build $BUILD --group parallel-mpi --jobs 4 --output-on-failure
```

`--jobs` counts processes: a test on four processes takes four places. The tests start their processes with `mpirun -np N --bind-to none`. `--set launcher=NAME` names another program; it must understand these options of Open MPI.

| Test | Program | Rows |
|---|---|---|
| `parallel.geometry` | `amhd-test-parallel` | `window.geometry`, `layout.*` |
| `parallel.equality` | the same | `fields.identical.*`, `masks.identical.*`, `counters.identical.*`, `bookkeeping.*`, `ledger.*` |
| `parallel.situations` | the same | `options.global_index`, `partition.*` |
| `parallel.failures` | the same | `rejection.global`, `error.identity` |
| `parallel.restart` | the same | `restart.*` |
| `parallel.flux` | the same | `seam.flux_ct.initial`, `seam.flux_ct.drift` |
| `parallel.seams` | `amhd-test-parallel-seams` | `seam.copies`, `seam.trace`, `seam.flux_ct.stokes`, `fault.*` |
| `parallel-mpi.np1` to `.np4` | `amhd-test-parallel-mpi` | `mpi.npN.*`, for the number N of processes |
| `parallel-mpi.np4-situations` | the same | `mpi.np4.partition.*`, `mpi.np4.series` |
| `parallel-mpi.np4-faults` | the same | `mpi.np4.fault.*` |
| `parallel-mpi.np4-seams` | `amhd-test-parallel-seams-mpi` | `mpi.np4.seam_trace`, `mpi.np4.stokes` |
| `parallel-mpi.run` | `amhd-test-parallel-run` | `mpi.run.*` |
| `parallel-mpi.scaling-np1` to `.scaling-np4` | `amhd-test-parallel-mpi` | `mpi.scaling.npN`: steps per second, no gate. They run alone; on a busy machine the numbers mean nothing. |

**How a row is read.**

- The measured value of an equality row is the number of values that differ. The gate is 0. The field `compared` says how many values were compared, and `max_location` names the first difference: the case, the grid, the step, the array and its index.
- A row with several limits gives the largest ratio of a value to its own limit. The gate is 1.
- `ERROR` means that nothing was compared, that the mesh was not cut as asked, or that the case did not do what it is named for. An example: no attempt was rejected in a case of rejected attempts.
- The rows of one walk through a case are judged together, so they give the same `elapsed_s`.
- On several processes each process compares what it holds. The numbers are added by messages of the test program itself, not of the group under test. The root writes the rows. An exception on one process ends all of them; the rows are then missing, and the receipt fails. A process that waits for ever is ended by the time limit of the test.

**What the programs look at.** All rows but those of `parallel.seams` and `parallel-mpi.np4-seams` use the public interface of the library. These two need the arrays of the pieces, which the library does not give out: `tests/test_parallel_seams.cpp` compiles `src/meridian_solver.cpp` into itself. It tests the same source, but not the same object file as the library. The fault rows change nothing in the solver. They put an object of their own before the exchange between the pieces, or before the group of processes. The object passes every call on and disturbs one thing.

**What stays behind.** `mpi.np4.series` leaves its directories below `artifacts/series-*` in the directory of the group, and `parallel-mpi.run` the outputs of its runs. Nothing is removed. The first takes the write permission from a directory to make a write fail; for the superuser that has no effect, and the row is then `ERROR`.

**By hand.** Each program has `--only PART` for the parts of the table above; without `--group-dir` it writes nothing and stops. Under the sanitizers (`AMHD_BUILD_TYPE=Debug AMHD_SANITIZE=1 AMHD_MPI=1`) set `ASAN_OPTIONS=detect_leaks=0` for the programs of `parallel-mpi`: Open MPI reports leaks of its own.

---

## 8. Extending the library

### 8.1 Authority first

Part 1 authorizes the planar pack only. Adding a problem, a geometry, a solver capability or an application use needs the following steps:

1. An owner decision recorded in `DECISIONS.md` (Appendix F of the proposal; part 2 is pending).
2. An entry in `Planar::AllowedProblems()`, or the corresponding allowlist of a new pack. `amhd-run` refuses anything not listed, with `unsupported`. Never bypass the allowlist.
3. A versioned schema change if deck keys change. Bump `schema=amhd-run-1` when the meaning of existing keys changes.

`AMHD_MPI=1` builds since step MP3 of the parallelization proposal. Formal parallel runs wait for package P8.

### 8.2 Adding a face solver

See [Section 4.3.5](#435-face-solvers-amps_mhdface_solverhpp). In short: implement `FaceSolver`, register it (built-in or at application start-up), and the column, `amhd-run`, the `<solver><order>` test schemes and the generic contract test pick it up with no further code change. The same authority rules apply as for any method change.

### 8.3 Adding a planar problem (after authorization)

1. Define the problem `struct` and its `…Cells`/`…Config` builders in `problems/planar/` (or a new pack directory with its own public include directory), in SI units with units in the member names.
2. Add the name to the allowlist.
3. In `apps/run.cpp`, add the deck keys in `MakeSchema` and the construction in `main`.
   - Key names must carry their unit suffix (`_m`, `_s`, `_T`, `_Pa`, `_kg_m3`, `_m_s`).
   - Dimensionless keys have no suffix.
4. Add an example deck under `examples/`.
5. Add tests (see below), and update `README.md`, `STATUS.md` and this manual.

### 8.4 Adding verification rows

1. Write the test contract first, as in `AGENTS.md`: purpose, oracle, units, frame, procedure, metrics, acceptance criterion, expected failure modes and predecessors.
2. Implement the oracle independently:
   - closed form, or the `reference/` library (which must not include solver headers), or an invariant;
   - never a frozen copy of current solver output.
3. Write rows with `RunContext::Write`. Fill `measured`, `unit`, `threshold`, `comparison`, `oracle` and `max_location`. A blocked row is `SKIP` with `predecessor` set; a numerical-path failure is `ERROR`; a measurement without a vote is `DIAGNOSTIC`.
4. Give the program a target in the library's `makefile` (its sources, libraries and flag set; [Section 2.9](#29-the-makefile-goals-build-tree-and-rules)), and register the test in the test table `tests/test_table.txt` ([Section 7.10](#710-the-test-table-and-the-runner)):
   - a row writer is an entry with `group`, `limit`, `needs amhd_<group>` and a command that passes `--group-dir {build}/results/<group>/current`, `--group <group>` and `--test-name <name>`, as the entries beside it do;
   - a plain unit test that only prints and exits 0 or 1 is wrapped: its command is `{build}/amhd-receipt --wrap <row> --group-dir … --group <group>` followed by the program and its arguments.
   Then check that `amps --build <build> --list` shows the new test with the intended properties.
5. Add every expected row to `tests/expected/<group>.txt`, derived from the specification and **not from a run**. Use `prefix … DIAGNOSTIC` only for genuinely diagnostic families.
6. Run the group and confirm `RECEIPT PASS`. Then confirm that the receipt fails if the new row is removed (or run `--self-test`).

### 8.5 Rules

- **Thresholds.** Never weaken a threshold, move the exclusion band, select a favourable phase, smooth exported state, or change an inventory entry because a test failed. A failure is evidence (§10 disposition).
- **Inventories.** Never change an inventory to match observed output. Inventory changes need the same justification as threshold changes.
- **Accepted limitations.** Only a versioned owner decision removes a failed row from the mandatory set. The row then becomes a `LIMITATION` entry, stays `FAIL`, and is reported in every receipt. There are two cases so far: DECISIONS item 19 (part 1, two rows of `planar-release`) and DECISIONS item 29 (stage A, six rows of `meridian`). A developer never adds one.
- **Production paths.** Tests exercise the production paths (`SolveFace`, `PlanarColumn::AdvanceTo`). The only test hook is `stage_fault`, which cannot change physical values. Do not add test-only physics.
- **Floors.** No floors, clipping or invented mass or pressure. Inadmissible states are refused or retried (§7).
- **Reference independence.** `reference/` never includes `include/`, `src/`, `problems/`, `analysis/` or `tests/`.
- **Placeholder tokens.** No file may contain the AMPS placeholder tokens (dollar-PREFIX-colon, dollar-ERRORLOG); see [Section 2.7](#27-why-the-default-amps-build-is-unaffected).
- **Results.** Do not overwrite results. New runs get new directories (`--begin` archives; `amhd-run` refuses an existing directory).
- **Commits.** Do not commit or push without the owner's explicit approval.

---

## 9. Troubleshooting

| Symptom | Cause and remedy |
|---|---|
| Make stops: "No rule to make target …/tests/….cpp" | A source that the makefile lists is missing. Restore the file; the makefile is the list of the sources ([Section 2.9](#29-the-makefile-goals-build-tree-and-rules)). The goal `libraries` builds the static libraries only. |
| Make stops with `AMHD_MPI=1`: the compiler does not find `mpi.h` | Give an MPI compiler, e.g. `AMHD_CXX=mpicxx`, or leave `AMHD_MPI` at `0`. |
| `amhd-run`: "--grid needs an amhd-run that was built with MPI" | Build with `AMHD_MPI=1`, in a build directory of its own. |
| `mpirun -np N amhd-run …` starts N equal runs, and all but one end with "output directory exists" | The program was built without MPI. Build with `AMHD_MPI=1`. |
| The runner ends with status 2 before any test | The command line, the test table or the build's record cannot be used; the message names the cause ([Section 7.10](#710-the-test-table-and-the-runner)). `--build` must name a tree made by the library's makefile. |
| Build error from a warning | Warnings are errors (`-Werror`). Fix the warning; do not drop the flag. |
| `RECEIPT FAIL … row X has status FAIL, required PASS` | A gate failed. Read the row's `reason`, `measured`, `threshold` and `max_location`, and the test's log in the runner's records. Do not edit the inventory. |
| `RECEIPT PASS WITH 2 ACCEPTED LIMITATIONS` | Expected for `planar-release`: the two step-start local rows of `hlld2` are `FAIL` as recorded (DECISIONS item 19). It is not a clean pass. |
| `RECEIPT FAIL … is an accepted limitation (recorded as FAIL) but has status …` | A `LIMITATION` row no longer fails, or was blocked. Do not edit the inventory: report it; the entry needs a new owner decision. |
| The rows `hlld2+shock-layer.piston_ramp.*` are `SKIP` in `qualification` | The Lagrangian reference of a `planar-release` run is missing from this build tree. Run `planar-release` first. |
| `RECEIPT FAIL … missing row` after `--test <one test>` | The receipt runs as fixture cleanup even when you select one test. Read the test's rows in `results/<group>/current/rows/`, run its program by hand ([Section 7.5](#75-running-the-groups)), or run the whole group. |
| A wrapped row is `ERROR` with `exit status 127` | The wrapped command was not found. `amhd-receipt --wrap` execs with `execv` and does not search `PATH`, so name wrapped commands in the test table with absolute paths (for example `{build}/<program>`). |
| `RECEIPT FAIL` with stale-token or digest problems | Rows come from an earlier run, or the binary was rebuilt after the rows were written. Re-run the whole group, so that `begin` issues a new token. |
| A row test fails with "missing run token … (group setup did not run)" | The executable was run without `amhd-receipt --begin` on that directory, or with `-FS` excluding setup. |
| Driven §9.3 rows are `SKIP` | The reference ladder is missing or did not qualify (uncertainty above 0.0015 local or 0.1% speed/work, or non-decreasing changes). Check `results/lagrangian-reference/` and the `hlld2.piston_ramp.reference` row. A SKIP blocks release; it is not a PASS. |
| A `….interrupted-<timestamp>` file appears in `results/lagrangian-reference/` | An earlier reference run was interrupted. `tests/run_lagrangian_reference.sh` renamed its `.partial` output aside before rerunning. Keep it for diagnosis; it is never used. |
| A `lagrangian_reference_*` test times out | The §9.3 fixture tests allow 1,800 / 3,600 / 14,400 / 28,800 s for 25,600 / 51,200 / 102,400 / 102,400 at dt/2 (the `limit` lines of the test table). The runner has no option that overrides a test's own limit. A timeout is an `ERROR`-class infrastructure failure, not a physics result: report it with the log, and do not reuse partial output. |
| `amhd-run` exit 2: "key '…': unknown key …" | A misspelt key or a wrong unit suffix (for example `length_km`). The message names the declared key that shares its stem. |
| `amhd-run` exit 2 on a line like `gamma = 2` or `gamma=2 # two` | Whitespace around `=` and inline comments are not allowed. |
| `amhd-run` exit 2: "problem '…' is not in the part-1 allowlist" | Only `planar-step` and `planar-piston` exist in part 1. |
| `amhd-run` exit 2: "cfl exceeds the forward-Euler admissibility limit of the reconstruction" | With `reconstruction=mc`, `cfl` must be ≤ 0.5. |
| `amhd-run` exit 3: "output directory exists" | No run overwrites another. Choose a new `--output`. |
| `AdvanceTo` returns `unsupported` from `SolveMovingWall` | Non-zero tangential velocity or field next to the wall. The moving wall supports only vanishing tangential state (part 1). |
| Rejections or `exhausted` with "nonpositive approximate wall pressure" | The wall recedes faster than the mirror-state solver can represent ($p-\rho\lvert w\rvert c_f\le0$ with Davis bounds). Halving $\Delta t$ does not change this. Part 1 has no receding-wall capability beyond that limit. |
| `AdvanceTo` returns `exhausted` | Every halving failed. Inspect `diagnostics().last_rejection` and set `attempt_log_min_steps`/`attempt_log_min_time_s` to record the attempts. The column still holds its last accepted state. Do not add floors. |
| `AdvanceTo` returns `singular` ("timestep below the time resolution") | The step was halved below the resolution of `time()`, or the signal speed is degenerate. Check the state for near-vacuum or extreme speeds. |
| `Create` returns `invalid_input` "knots must be strictly increasing" | `PistonConfig` already adds $T_r$. Append later knots only, or rebuild the list in sorted order without duplicates. |
| Bitwise tests (uniform preservation) fail in your own build | Check that the build uses `-ffp-contract=off -fno-fast-math` and C++17 without fast-math variants. Consumer translation units compile the inline header functions too. |
| `general.no_amps_placeholders` fails | A file under the library contains one of the two AMPS placeholder tokens. Remove it; describe the tokens in words if needed. |

---

## 10. Implementation notes

These are the places where the code, which this manual follows, differs from the proposal's sketches. The implementation choices that fill gaps in the proposal are recorded in `DECISIONS.md` (items 1–11). Items 12–13 record the correction to the face-kernel wall test and the kernel fixes described in [Section 4.3](#43-amps_mhdriemannhpp-the-face-kernel).

1. **A1 interfaces.**
   - Proposal A1 sketches `Result` as a `std::variant` alias with an unsigned `Error::index`, tracer fractions in the primitive state, and `Problem`/`Solution`/`Trial` objects.
   - The code has a `Result<T>` class wrapping a variant, `Error::index` as `std::int64_t` with −1 meaning "none", no tracers, and a concrete `PlanarColumn` class.
2. **§3.2 targets.**
   - Part 1 has `amhd_types`, `amhd_common` (parser, SHA-256, rows), `amhd_solver`, `amhd_problems`, `amhd_analysis`, `amhd_reference`, `amhd-run` and `amhd-receipt`.
   - Part 1 has no archive reader or writer target and no `amhd-inspect`; stage A of part 2 adds them under `archive/` ([Section 11.9](#119-the-archive-and-the-independent-references)).
   - The build has no install or export rules.
3. **E2 commands.**
   - The listed `solar-cap-1` and `magnetic-ring-1` decks, `--compare-columns` and `amhd-inspect` belong to part 2: `magnetic-ring-1` and `amhd-inspect` to stage A ([Chapter 11](#11-part-2-stage-a-the-spherical-meridian-library-experimental)), `solar-cap-1` and `--compare-columns` to stage B ([Chapter 12](#12-part-2-stage-b-the-solar-packs-the-cap-run-tracking-and-the-series-archive-experimental)). `run_review.sh` does not run them; it checks only that an incomplete `solar-cap-1` deck is refused with exit 2 ([Section 7.9](#79-the-review-script)).
   - `run_review.sh` builds with the library's makefile and runs the groups with the runner of the AMPS test application; until DECISIONS item 59 it used CMake and CTest.
   - The `general` and `bounded` groups are also run in the sanitizer build.
4. **`AMHD_SOLAR`** changes nothing in part 1, which has no solar code. It switches the solar code of part 2, stage B ([Section 2.3](#23-options)).
5. **§7 "recheck the bound in both stages".** The stage recheck uses the forward-Euler admissibility limits (Courant number 1 for constant data, 0.5 for MC), evaluated with the actual face signal speeds, not the planning CFL of 0.35 (DECISIONS item 1).
6. **§7 "recompute the affected shared flux … using the declared HLL fallback".** In the planar column, the HLLD-to-HLL fallback is decided inside `SolveFace` for each face, before any flux is committed, and is reported per reason. The "adjacent voltages", "corner neighbors" and CT checks refer to part-2 multidimensional induction.
7. **Moving-wall restriction.** `SolveMovingWall` supports only states with zero tangential velocity and field (§9.1 uses exactly such states). Any other input is `unsupported`, not approximated.
8. **E4 rows.**
   - The rows carry the fields `comparison` and `extra` in addition to the E4 list.
   - They use a fifth status, `DIAGNOSTIC`, for measurements without a vote: §9.2 wall heating and the §10 matrix.
   - Unit tests that only print `PASS`/`FAIL` lines are reduced to one row each by `amhd-receipt --wrap`.
9. **§9.2 gates.** Speed and work are scored on the finest grid (6,400 cells); the other levels are reported in `extra` (DECISIONS item 3).
10. **§10A start-up record.** It is implemented through `PlanarConfig::attempt_log_min_steps`/`attempt_log_min_time_s` and `ColumnDiagnostics::attempts`. The diagnostic matrix uses 32 steps / 1 s.

---

## 11. Part 2, stage A: the spherical-meridian library (EXPERIMENTAL)

### 11.1 Status and scope

**Everything in this chapter is EXPERIMENTAL.** The code compiles and its kernels (mesh, staggered fluxes) have been measured against an independent oracle. The tests of the two-dimensional update were first run on 20 December 2026, after the owner approved the gates of DECISIONS item 21 (term 4 of item 20 forbade scoring any solver result before that). The first formal run of the whole group was made the same day: 71 of the 77 rows passed and 6 failed (the order of accuracy on the coarsest mesh pair, and the angular momentum of the torsional wave), so its receipt was FAIL. The owner then accepted the six rows as limitations; they stay FAIL on record (DECISIONS item 29; [Section 11.10](#1110-verification-the-group-meridian)). The current formal run reads PASS WITH 6 ACCEPTED LIMITATIONS: 72 PASS and 6 FAIL of 78 rows. That is not a clean pass, and the label of this chapter is unchanged. Do not use this part for science. `STATUS.md` holds the current state and the results.

Stage A is the **generic** part of part 2: axisymmetric ideal MHD on spherical rings with constrained transport, restart, the portable archive, and two non-solar problem packs. It contains no gravity, no heating, no rotation frame, no wind and no cap; those belong to stage B ([Chapter 12](#12-part-2-stage-b-the-solar-packs-the-cap-run-tracking-and-the-series-archive-experimental)), which is in progress: its gates were approved on 20 December 2026 (DECISIONS item 30), and it has development results but no row of record.

Stage A is serial, is not linked into AMPS, and reads no SEP or event data.

### 11.2 The discrete model

**Geometry.** Cells are rings: `r_i ≤ r ≤ r_{i+1}`, `θ_j ≤ θ ≤ θ_{j+1}`, all azimuths. The polar axis may be a boundary of the mesh (θ = 0 or θ = π); faces and edges on the axis have exactly zero measure. Components are along the right-handed orthonormal basis (r, θ, φ); R = r sin θ is the lever arm and z = r cos θ the axial coordinate. The inertial frame is the only frame.

**Unknowns** (all SI):

| Quantity | Where | Unit | Meaning |
|---|---|---|---|
| `mass` | cell | kg | ∫ρ dV |
| `pr`, `ptheta` | cell | kg m s⁻¹ | ∫ρ v_r dV, ∫ρ v_θ dV (component integrals, not Cartesian momenta) |
| `lz` | cell | kg m² s⁻¹ | axial angular momentum ∫ρ R v_φ dV |
| `etot` | cell | J | ∫[p/(γ−1) + ρv²/2 + B²/2μ0] dV |
| `tag_mass[q]` | cell | kg | mass of passive tag q (up to `kMeridianMaxTags` = 4) |
| `flux_r` | radial face | Wb | ∫B_r dA, positive toward +r |
| `flux_theta` | conical face | Wb | ∫B_θ dA, positive toward +θ |
| `flux_phi` | cell | Wb | ∫B_φ dA over one meridian section of the cell |

No cell-centred poloidal field is evolved. The cell field used for pressure recovery and reconstruction is the volume mean implied by the face fluxes (`MeridianMesh::cell_Br_T`, `cell_Btheta_T`).

**Divergence-free field.** One voltage `emf_phi` [V] (E_φ times the ring length) lives on every edge ring. Faraday's law is applied as

```
d(flux_r)/dt     = −[V(i, j+1) − V(i, j)]        d(flux_theta)/dt = +[V(i+1, j) − V(i, j)]
```

so the signed sum of the four face fluxes of a cell never changes. Initial fluxes are corner differences of a flux function Ψ [Wb] (`flux_r = Ψ(i, j+1) − Ψ(i, j)`, `flux_theta = −[Ψ(i+1, j) − Ψ(i, j)]`), which makes that sum zero from the start.

**Regular variables near the axis.** Rotation is carried as ω = v_φ/R [rad s⁻¹] and the toroidal field as β = B_φ/R [T m⁻¹]; both are finite on the axis.

**Lever arms on a face** (DECISIONS item 27). A face state needs v_φ and B_φ, so ω and β are multiplied by a lever arm of the face. Three moments of R exist on a face, and each flux needs a particular one:

| Flux through the face | What it integrates | Moment that makes it exact for face-constant ω and β |
|---|---|---|
| Axial angular momentum | ∫ R · (flux of φ-momentum) dA, and that flux is itself ∝ R | ⟨R²⟩ with the area weight |
| Total pressure, energy (terms in v_φ², B_φ², v_φB_φ) | ∫ (…) dA with (…) ∝ R² | ⟨R²⟩ with the area weight |
| Toroidal flux (induction) | ∮ E·dl along the meridian trace of the face, E ∝ R | ⟨R⟩ along the trace (weight dθ on a radial face, dr on a conical face) |

- The solver therefore builds the face state with the **root-mean-square lever arm** L = √⟨R²⟩, multiplies the φ-momentum flux by L again for the angular momentum, and multiplies the induction flux of B_φ by ⟨R⟩_line / L.
- The three moments (area mean, rms, line mean) agree to O((cell width / R)²). That is an ordinary second-order difference everywhere except in the cell columns next to the polar axis, where the cell width is the lever arm.
- Until 20 December 2026 the area mean ⟨R⟩ served for all three. In the first column that made the angular-momentum flux 8/9 and the induction flux 4/3 of their exact values, so a torsional Alfvén wave ran 8.9% too fast there on every mesh, and the error of B_φ/R in that column stayed near 14% of the wave amplitude however fine the mesh. The second column carried about 1.5%.
- With the moments above the same error falls with the mesh like everywhere else (0.79%, 0.23%, 0.064% on 32×64, 64×128, 128×256).
- On the slab every lever arm is 1 and nothing changes. Without toroidal components (v_φ = B_φ = 0) results are unchanged bit for bit.

**One step.** Two-stage strong-stability-preserving Runge–Kutta:

```
K0 = L(U, t);   Y = U + dt K0;   K1 = L(Y, t + dt);   U' = (U + Y + dt K1) / 2
```

The operator L (1) recovers cell primitives, (2) fills two ghost layers, (3) reconstructs each primitive linearly in (r, θ) about the volume centroid with the monotonized-central limiter (order 2) or uses the cell value (order 1), (4) solves one Riemann problem per face with the selected face solver, (5) builds one voltage per edge from the four adjacent face solutions with the upwind constrained-transport composition of Mignone & Del Zanna (2021), using each face solver's own coefficients, and (6) differences the face fluxes, adds the geometric momentum sources (T_θθ + T_φφ)/r and (T_φφ cot θ − T_rθ)/r with exact cell integrals of 1/r and cot θ/r, and curls the edge voltages.

**Time step and rejection.** The step is planned as `dt = cfl · min 2V / Σ(A_f α_f)` with `cfl` = 0.35. The second stage is rejected when its own cellwise Courant number exceeds 1 (order 1) or ½ (order 2), or when a cell has non-positive density or pressure, or a tag fraction leaves [0, 1]. A rejected attempt is discarded whole; the step is retried from the unmodified parent with half the step, at most `max_halvings` (8) times, and then fails with `Code::exhausted`. Nothing is clipped, floored or repaired.

**If the face solver falls back.** When `hlld` reports a flagged HLL substitute on a face, every edge that touches that face is recomputed as a complete two-wave stencil (coefficients and upwinded velocities), and the substitution is counted (`face_fallbacks`, `compatible_hll_edges`).

**Boundaries** (`MeridianBoundary`):

| Value | Meaning |
|---|---|
| `axis` | A θ boundary on the polar axis: zero flux, zero edge voltage, mirror ghosts (v_θ and B_θ odd; all else, ω and β even). Refused for a boundary that is not on the axis and for radial boundaries |
| `exterior` | Ghost cells, ghost faces and boundary-edge voltages come from the problem's analytic exterior solution |
| `copy` | Zero-gradient continuation (verification) |
| `periodic` | Wrap-around (Cartesian slab only) |

**Modes.** `subtract_equilibrium` evaluates the operator of the problem's quiet state once and advances with the face differences of the live flux minus its quiet counterpart, so that a discrete equilibrium is held to rounding; the time integral of the difference from the unsubtracted operator is the `equilibrium` term of the raw ledger ([Section 12.3](#123-what-the-solver-does-differently-in-stage-b)). **Caution:** the stage A packs supply no quiet state, so their quiet state is the initial state (the default of `MeridianProblem::QuietState`), and a perturbation present in the initial data has zero first derivative and is held fixed. A perturbed run needs a pack that supplies its quiet state apart from the initial state, as the solar packs of stage B do (N11 in `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v5_1.md`). Since 20 December 2026 the subtraction is made once at the faces, with one shared reference mass flux for continuity and tags; until then it was made cell by cell. Tags in this mode need that reference mass flux, which the stage A packs do not supply, so such a run is refused (`Code::unsupported`). Gravity and heating are stage B options ([Section 12.3](#123-what-the-solver-does-differently-in-stage-b)); without them the stored energy is gas, kinetic and magnetic, with no potential term, as before. Equilibrium subtraction is outside the stage A gates (DECISIONS item 21). `freeze_fluid` holds the fluid integrals fixed and evolves only the magnetic fluxes (kinematic induction tests).

**Cartesian slab.** `MeridianMesh::CreateCartesian` describes an (x, y) slab of unit depth with the same class. It exists so that the two-dimensional update can be compared with the qualified planar column in each direction; components are then (x, y, z).

### 11.3 `amps_mhd/meridian_mesh.hpp`: the mesh

```cpp
MeridianMeshSpec spec;            // r_min_m, r_max_m, theta_min_rad = 0, theta_max_rad = pi,
spec.r_min_m = 1.0;               // nr, ntheta, spacing = RadialSpacing::uniform | logarithmic
spec.r_max_m = 2.0;
spec.nr = 128;
spec.ntheta = 256;
Result<MeridianMesh> mesh = MeridianMesh::Create(spec);
```

Other constructors: `FromFaces(r_face_m, theta_face_rad)` for arbitrary strictly increasing faces, `CreateCartesian` and `CartesianFromFaces` for the slab. Invalid input (non-positive radius, angles outside [0, π], non-increasing faces, more than 2²⁰ cells per direction) is refused with `Code::invalid_input`.

Index helpers: `cell(i, j)`, `radial_face(i_face, j)`, `conical_face(i, j_face)`, `edge(i_face, j_face)`; counts `cells()`, `radial_faces()`, `conical_faces()`, `edges()`.

| Accessor | Unit | Exact value |
|---|---|---|
| `volume_m3(i, j)` | m³ | 2π (r₊³ − r₋³)/3 · (cos θ₋ − cos θ₊) |
| `area_r_m2(i_face, j)` | m² | 2π r² (cos θ₋ − cos θ₊) |
| `area_theta_m2(i, j_face)` | m² | π (r₊² − r₋²) sin θ |
| `ring_length_m(i_face, j_face)` | m | 2π r sin θ |
| `area_phi_m2(i, j)` | m² | (r₊² − r₋²)/2 · Δθ (one meridian section) |
| `lever_section_m3(i, j)` | m³ | ∫R dA_φ = V/2π |
| `centroid_r_m(i)`, `centroid_theta_rad(j)` | m, rad | volume centroids |
| `mean_lever_arm_m`, `mean_lever_arm2_m2` | m, m² | ⟨R⟩, ⟨R²⟩ over the cell |
| `radial_face_lever_arm_m`, `conical_face_lever_arm_m` | m | ⟨R⟩ over a face (area weight); kept for analysis, no longer used by the solver |
| `radial_face_rms_lever_arm_m`, `conical_face_rms_lever_arm_m` | m | √⟨R²⟩ over a face (area weight): the lever arm of the face state |
| `radial_face_line_lever_arm_m`, `conical_face_line_lever_arm_m` | m | ⟨R⟩ along the meridian trace of a face (weight dθ, dr): the toroidal induction flux |
| `inv_r_integral_m2`, `cot_over_r_integral_m2` | m² | ∫dV/r, ∫cot θ dV/r (geometric sources) |
| `cell_Br_T`, `cell_Btheta_T` | T | cell means of the poloidal field from two face fluxes |
| `sin_face(j)`, `cos_face(j)`, `axis_face(j)` | – | exact 0, ±1 on the axis |

The last angular face of a full shell is the double nearest π; its sine and cosine are evaluated with a two-word π, so both poles are equally accurate. The measures agree with an independent quadrature to 1.3 × 10⁻¹⁵ (development result, `STATUS.md`).

### 11.4 `amps_mhd/meridian_induction.hpp`: staggered fluxes

| Function | Purpose |
|---|---|
| `ZeroFluxes(mesh)` | A `MeridianFluxes` of the right sizes, all zero |
| `SetPoloidalFluxesFromPsi(mesh, psi_Wb, &fluxes)` | Fluxes from corner values of Ψ(R, z); along each axis segment Ψ must be one constant (a gauge value), otherwise the call is refused. `flux_phi` is left unchanged |
| `ApplyEdgeVoltages(mesh, emf_phi_V, dt_s, &fluxes)` | One Faraday update; a nonzero voltage on an axis edge is refused |
| `MeasureFluxImbalance(mesh, fluxes)` | Largest signed flux sum of a cell, absolute, relative to the cell's unsigned sum, and the mesh scale |
| `CellFluxSum(mesh, fluxes, i, j)` | The signed sum of one cell [Wb] |

### 11.5 `amps_mhd/meridian_solver.hpp`: the update

**Problem interface.** A problem supplies analytic data only; every callback is pure.

```cpp
class MeridianProblem {
 public:
  virtual std::string Name() const = 0;
  virtual bool InitialDataContainJump() const = 0;                     // scope rule, DECISIONS item 20 term 5
  virtual Result<MeridianState> State(const MeridianPoint& at) const = 0;   // initial data and exterior solution
  virtual Result<double> PsiWb(const MeridianPoint& at) const = 0;          // flux function at the start time
  virtual Result<double> BoundaryVoltageV(const MeridianPoint&) const;      // default 0: static exterior field
};
```

`MeridianPoint` carries `time_s`, `x1` (r), `x2` (θ), `R_m` (exactly 0 on the axis) and `z_m`. `MeridianState` carries `rho`, `p`, `v`, `B` (components r, θ, φ) and tag fractions. `InitialDataContainJump()` has no default: every pack must state whether it starts from a shock jump, because the qualified scope of part 1 is smoothly driven shocks (DECISIONS item 19).

**Options** (`MeridianOptions`):

| Field | Default | Meaning |
|---|---|---|
| `face.solver`, `face.gamma`, `face.mu0` | – | Face solver (`FindFaceSolver("hlld")`), ratio of specific heats, permeability |
| `order` | 2 | 1: piecewise constant; 2: limited linear |
| `cfl` | 0.35 | Planning number, in (0, 1] |
| `max_halvings` | 8 | Retries of a rejected step |
| `inner`, `outer`, `lower`, `upper` | exterior, exterior, axis, axis | Boundary rules at r_min, r_max, θ_min, θ_max |
| `tags` | 0 | Number of passive tags |
| `subtract_equilibrium`, `freeze_fluid` | false | Modes of §11.2 |
| `fault`, `stage_fault` | none, null | **Tests only.** Deliberate defects and a hook that rejects an attempt. A run with either is never a qualification result |

**Solver** (`MeridianSolver`):

| Member | Purpose |
|---|---|
| `Create(mesh, problem, options, start_s)` | Builds the initial state from the problem; validates everything; fails with `invalid_input`, `unsupported` or `nonphysical` |
| `AdvanceTo(time_s)` | Steps until exactly `time_s` |
| `Step(dt_max_s)` | One step of at most `dt_max_s` |
| `StepToward(time_s)` | One step, landing exactly on `time_s` if within reach |
| `solution()` | The accepted `MeridianSolution` (cell integrals, fluxes, `time_s`, `generation`) |
| `Primitives()` | ρ, p, v_r, v_θ, ω, B_r, B_θ, β and tag fractions of the accepted state |
| `Ledger()` | Conservation ledger, one line per quantity |
| `Imbalance()` | Flux imbalance of the accepted fluxes |
| `counters()` | Steps, rejected attempts and the last reason, face solves, HLL substitutes, degenerate limits, slope reductions, minima, and the two flux-balance measures described below |
| `SampleOperator()` | The operator of the accepted state without advancing: cell rates, edge voltages, face fluxes and the branch reports of every face |
| `Snapshot()`, `Restore(...)` | Restart, §11.6 |

On any failure the accepted state is the last one that was committed; a failed step changes only the rejection history.

**Flux-balance measures.** Constrained transport keeps the signed sum of the face fluxes of every cell. Three numbers describe how well (proposal §11, "Normalizations"):

| Number | Definition | Use |
|---|---|---|
| `counters().max_flux_drift` | Largest value, over the cells and the accepted steps, of \|signed flux sum now − at the start\| divided by the local scale. The local scale is the cell's initial sum of unsigned face fluxes plus twice the cumulative absolute time-integrated voltage of its four edges (each edge enters two faces of the cell). A changed sum on a zero scale records 1. A change below the smallest normal binary64 number (2.2 × 10⁻³⁰⁸, read as Wb) counts as zero, because subnormal numbers carry no relative precision | Gated at 10⁻¹² |
| `Imbalance().max_abs_Wb / max_unsigned_Wb` | Largest signed flux sum of a cell divided by the largest unsigned flux sum on the mesh, for the accepted state | Gated at 10⁻¹⁰ |
| `counters().max_flux_imbalance` | Largest signed flux sum of a cell divided by the same cell's current unsigned flux sum: the local fraction | Reported only |

The local fraction is of order one in a cell that a compact field has left: the fluxes that remain there are rounding residue of earlier values. Until 20 December 2026 the tests gated it, and the flux-loop row failed on it (DECISIONS item 26).

**Ledger.** Each `MeridianLedgerLine` holds `initial`, `current`, `boundary` (time-integrated inflow), `source` (time-integrated sources: the geometric sources and, since stage B, gravity and heating), `equilibrium` (zero in the effective ledger `Ledger()`; in the raw ledger `RawLedger()` of stage B, the correction term that carries the difference between the unsubtracted operator and what was applied, [Section 12.3](#123-what-the-solver-does-differently-in-stage-b)), `residual = current − initial − boundary − source − equilibrium` and `scale` (the sum of the absolute operands). The boundary, source and equilibrium terms are booked once per accepted step: the stage rates are combined with their Runge–Kutta weights, and the step's net increment is added; a rejected step adds nothing. The scale sums the operands by absolute value, before any cancellation: the integral of every cell at the start and now, and, for every accepted step with the same weights, the flux through every non-axis boundary face, the source of every cell and the unsigned `equilibrium` term. A line whose total vanishes by symmetry, such as the polar momentum of a state that is symmetric about the equator, therefore keeps a scale of the size of its operands. Until 20 December 2026 the scale summed |initial|, |current| and the absolute value of each step's net increment. For such a line those are rounding residues, and three rows of the first stage A run failed on the ratio (DECISIONS item 25). The sums are compensated. The stage A gate is `|residual| ≤ 10⁻¹⁰ · scale`.

**A mesh in several pieces (`amps_mhd/meridian_layout.hpp`; EXPERIMENTAL, a development step).** The solver can cut its mesh into rectangles, the *pieces*: in radius, in angle or in both. These are steps MP2a and MP2b of `PARALLELIZATION_PROPOSAL_v1.md` (DECISIONS items 71, 72, 75 and 76). **By itself this does not make a run faster:** all pieces live in one process and are advanced one after the other. It does when each piece gets a process of its own ("A mesh over several processes" below). A caller who wants results needs none of it; without a layout the solver has one piece, and that is the solver of every formal run.

```cpp
// The mesh made in Section 11.3 in six pieces: three radial parts, two angular ones.
Result<MeridianLayout> layout = MeridianLayout::Create(mesh.value().nr(), mesh.value().ntheta(), 3, 2);
Result<MeridianSolver> solver = MeridianSolver::Create(mesh.value(), problem, options, 0.0, layout.value());
```

| Call | Meaning |
|---|---|
| `MeridianLayout()` | The mesh is not cut |
| `MeridianLayout::Create(nr, ntheta, pr, ptheta)` | `pr` radial parts times `ptheta` angular parts. Part `a` of a direction with `n` cells begins at the cell `floor(a n / parts)`, so parts differ by at most one row or column. Refused (`Code::invalid_input`): fewer than one part, or a part of a cut direction with fewer than 4 cells |
| `radial_cut(a)`, `angular_cut(b)` | First index of a part |
| `owner_of_cell`, `owner_of_radial_face`, `owner_of_conical_face`, `owner_of_edge` | The piece that computes an object. A face or edge on a cut belongs to the piece with the lower index; every object has one owner |
| `MeridianSolver::Create(…, start_s, layout)`, `Restore(…, snapshot, layout)` | The last argument is optional |
| `MeridianSolver::layout()` | The layout of the solver |

- *What does not depend on the layout, bit for bit:* the state, the time steps, the counters, the rejection history, the text and index of an error, and every array that `Primitives`, `SampleOperator`, `LastStepFluxes` and `Snapshot` return.
- *What may differ in its last digits:* the accumulated boundary, source and correction terms of the ledgers, and what is formed from them (residual, scale, the audit's comparison with the ledger). Each piece sums its own part; the parts are then added in the order of the pieces. The inventories (`initial`, `current`) are summed over the cells in the storage order of the mesh, whatever the pieces are, and are equal.
- *Restart.* A snapshot holds the whole mesh and does not depend on the layout that wrote it. `Restore` takes any layout.
- *`solution()`* of a solver in several pieces within one process returns a copy of the whole state, which this call brings up to date. Call it again after a step; do not keep the reference.
- *Lockstep.* All arms need the same layout (`Code::invalid_input` otherwise).
- *Refused:* a cut in radius of a mesh with periodic radial boundaries, and a cut in angle of a mesh with periodic angular boundaries (`Code::unsupported`); a layout made for a mesh with other numbers of cells (`Code::invalid_input`).
- *Indices in options and errors* are always those of the mesh.

**A mesh over several processes (`amps_mhd/process_group.hpp`, `amps_mhd/mpi_process_group.hpp`; EXPERIMENTAL, step MP3, DECISIONS items 79 and 80).** Given a group of processes, the solver puts piece `n` of the layout into process `n`. All processes then hold one solver together, and each advances its own piece. Such runs are development evidence and qualify nothing (DECISIONS item 65, PA-13).

```cpp
// The application has started MPI.  The library duplicates the communicator.
Result<std::shared_ptr<ProcessGroup>> group = MakeMpiProcessGroup(communicator);
int size = group.value()->size();
Result<MeridianLayout> layout = MeridianLayout::Create(mesh.value().nr(), mesh.value().ntheta(), size, 1);  // radial slabs
Result<MeridianSolver> solver = MeridianSolver::Create(mesh.value(), problem, options, 0.0, layout.value(), group.value());
Status st = solver.value().AdvanceTo(t_s);  // every process makes the same calls
```

| Name | Meaning |
|---|---|
| `ProcessGroup` | What the library needs of the processes that share a calculation: their number, the number of this one, messages between two of them (`Swap`), the smallest of numbers (`Least`), a copy from one to all (`Broadcast`) and blocks from all to all (`ShareWithAll`). An interface of the core, without MPI. Process 0 is the *root* |
| `MakeMpiProcessGroup(communicator)` | The implementation on MPI, in the library `amhd_mpi`. It duplicates the communicator, so its messages cannot be mistaken for the application's. It never starts or stops MPI. `MPI_THREAD_FUNNELED` is enough. The last owner of the group must let it go before `MPI_Finalize` |
| `MeridianSolver::Create(…, layout, processes)`, `Restore(…, layout, processes)` | The last argument is optional. Without it, nothing of this paragraph applies |
| `time_s()`, `generation()` | The clock. Every process answers |
| `WholeSolution()`, `WholeHeating_W()` | The state and the heating of the whole mesh, for the root |

Rules for the caller:

- *Creation, `Restore`, every call that steps and the calls marked COLLECTIVE in the header are made by all processes, in the same order and with the same arguments.* Mesh, names, options, start time, layout and target times are compared; a difference is refused on every process with `Code::invalid_input`. The lockstep calls also compare which solvers they are given. The functions of the problem cannot be compared, only its names, and a call that one process does not make leaves the others waiting.
- *Every call returns the same `Status` on every process.* A failure is the one that the solver in one piece reports, with its code, index and text.
- *What the calls return.* `solution()`, `quiet_solution()` and `heating_W()` return what this process holds, its piece, without a message. `WholeSolution`, `Primitives`, `SampleOperator`, `LastStepFluxes` and `Snapshot` gather the whole mesh on the root; elsewhere they return `Code::unsupported`, "on the root process only", and `Snapshot` an empty record. Everything else (clock, counters, ledgers, totals of the sides, audit) has one answer on every process.
- *There may be more processes than pieces.* Those without a piece take part in every collective call and hold no arrays. Fewer processes than pieces are refused.
- *Restart.* `Restore` reads the record of the root and ignores what the others pass. The number of processes and the layout may differ from those of the run that wrote it.
- *Results.* What does not depend on the layout, bit for bit, does not depend on the number of processes. The last digits of the ledgers are those of the same layout within one process. All processes must run the same executable on the same type of processor.
- *An exception* (memory that is not there) leaves a process out of step with the others, which wait for it. The application has to end them all, for example by `MPI_Abort`. A failure of MPI itself ends the program.
- *Lockstep.* All arms need the same group.
- *One thread at a time* uses a solver. That holds for the const calls too, because several of them keep what they form.

**How the source of the update is organized.** `src/meridian_solver.cpp` has three parts since step MP1 (DECISIONS items 67 to 69); steps MP2a and MP2b gave the second and the third a mesh in several pieces, and step MP3 several processes.

| Part | Where | What it holds |
|---|---|---|
| A piece | `struct Piece` in `src/meridian_solver.cpp` | One rectangle of cells: its part of the state and of the stage arrays, the tables of the problem's data, the work arrays of one evaluation, and the routines that loop over its cells. It reads the mesh through a `MeridianWindow`. It knows which of its four sides is a boundary of the mesh and which is a *seam* to another piece, and it computes the faces and edges that it owns and no others |
| The driver | `MeridianSolver::Impl` | What belongs to the run: the stepping (plan, attempt, commit), the ledgers, the counters, the boundary audit and the public calls. It runs the phases over its pieces, finds the failure that a solver in one piece would report, and forms from the pieces what the public calls return for the whole mesh |
| The transport | `MeridianPieceTransport` in `src/meridian_transport.hpp` | What crosses a seam between two pieces. A piece lists the places in its arrays that an exchange reads and writes; the transport copies between them and knows no physics. `MeridianLocalTransport` serves pieces in one process. `MeridianMessageTransport` serves one piece in each process: it packs what crosses one side into one message, sends it through the `ProcessGroup` and unpacks what arrives. At creation the two processes at a seam compare their lists |

One evaluation of the spatial operator is five phases of every piece, with the calls of the transport between them:

| Phase | Routine of the piece | What it forms | Then the driver calls |
|---|---|---|---|
| A | `PhaseRecover` | The primitives of the cells | `Agree`: did the recovery fail anywhere? |
| | `GhostCellsRadial`, `GhostCellsAngular` | Ghost cells on the physical sides | `Exchange(cells_radial)`: the primitives of two rows of cells, both ways; then `Exchange(cells_angular)`: the primitives of two columns of cells, both ways, the ghost rows included, which brings the corners |
| B | `PhaseSlopesAndMarks` | Limited slopes and the marks of the shock-front switch | nothing |
| C | `PhaseFaces` | The Riemann problem of every owned face, then the effective fluxes | `Exchange(faces)`: the fluxes of the seam's faces from their owner; both ways the edge data of two rows of conical faces (radial seam) or of two columns of radial faces (angular seam) |
| D | `PhaseEdges` | Ghost face data on the physical sides and one voltage per owned edge, raw and applied | `Exchange(voltages)`: the voltages of the seam's edges from their owner |
| E | `PhaseRates` | The curl, cell rates, sources, the sums of the ledger and the bound of the time step | `Agree`, which also finds the smallest bound |

`amps_mhd/meridian_window.hpp` declares `MeridianWindow`: the cells `[i0, i0 + nr) × [j0, j0 + ntheta)` of a `MeridianMesh`. Its sizes and its index functions (`cell`, `radial_face`, `conical_face`, `edge`) are those of the rectangle, for the arrays of a piece. Its geometric accessors take the same local indices and return the number of the whole mesh at the shifted index, so that a geometric number does not depend on how a mesh is cut. `MeridianWindow::Whole(mesh)` is the window of a mesh in one piece. `mesh_cell`, `mesh_radial_face`, `mesh_conical_face` and `mesh_edge` give the index in the mesh, and `touches_inner`, `touches_outer`, `touches_lower` and `touches_upper` say which sides lie on a boundary of the mesh. The window keeps a pointer to the mesh, which must outlive it and must not be moved.

Every exchange serves all radial seams first and then all angular ones. Where a radial and an angular seam cross, four pieces meet at one edge. Its voltage belongs to the piece inside and below it, and reaches the piece diagonally opposite in two steps: outward, then upward. The ghost cells in the corners take the same way.

Between processes the two passes are two rounds of messages, and the second is packed after the first has arrived. All drivers run the same program. They stay in step because every decision rests on values that are the same everywhere: what the caller gave, the agreements, and the partial sums of all pieces, which every process receives when a step is accepted. Every process books the same ledgers from them. The inventories are summed on the root, over the cells in the storage order of the mesh, and sent to all.

### 11.6 `amps_mhd/meridian_restart.hpp`: restart

`MeridianSolver::Snapshot()` returns a `MeridianRestart`: the identity of the run (geometry, faces, problem name, face solver, γ, μ0, order, CFL, boundaries, modes, start time), the accepted arrays, the three words of every compensated ledger sum, the per-edge scale of the flux drift, and the counters with the rejection history. Since stage B it also holds the stored-energy convention with its potential moments, the identity of the quiet state, the raw and sector ledgers, the per-side boundary totals, the heating integral and the accumulators of the boundary audit ([Section 12.3](#123-what-the-solver-does-differently-in-stage-b)). Since DECISIONS item 35 it also holds the shock-front switch and its threshold, beside the two counters of the switch ([Section 12.3.1](#1231-the-shock-front-switch)). It is taken only from an accepted state.

`MeridianSolver::Restore(mesh, problem, options, snapshot)` rebuilds the solver from the same inputs and continues bit for bit. It refuses a record whose identity differs from the inputs (`Code::generation_conflict`, naming the field) and a record that is internally inconsistent (`Code::corrupt`).

| Function | Purpose |
|---|---|
| `EncodeRestart(record)` | Bytes: magic, byte-order mark, length-prefixed little-endian fields, SHA-256 of all preceding bytes. Two layouts are written (DECISIONS item 31, reading aa). A record whose switch is `none`, whose threshold has the bits of +0 and whose counters `shock_cells` and `shock_faces` are zero is written with the magic `AMHDRST3`: a run without the shock-front switch writes the same bytes as before the switch existed. Any other record, that is every record of a run with the switch, is written with the magic `AMHDRST4`: the same fields, followed after the last field of the body by the switch block, the switch as a 32-bit integer (`MeridianShockSwitch`), its threshold as a binary64 number and the two counters as 64-bit integers. Earlier layouts are refused as a wrong magic: `AMHDRST1` had no drift scale and no drift counter; `AMHDRST2`, the stage A layout, had none of the stage B fields |
| `DecodeRestart(bytes)` | Reads both layouts and gives the four fields of the switch block their zero values for `AMHDRST3`. Refuses a wrong magic or byte order, truncation, trailing bytes, an implausible length, a digest mismatch, and an `AMHDRST4` record whose switch block is all zero, so that every record has one encoding (`Code::corrupt`) |
| `RestartDigestHex(bytes)` | The digest of a record |
| `WriteRestartFile(path, record)`, `ReadRestartFile(path)` | File form; written to `path.partial` and renamed |

This byte format is a restart file, not the archive of §11.9; carrying the restart record inside the archive is owed.

### 11.7 `amps_mhd/problems/meridian.hpp`: the non-solar packs

Namespace `AMPS::MHD::Meridian`. All use the fixture of proposal §12 through `AxialBackground` (`r0_m`, `rho_kg_m3`, `alfven_m_s`, `sound_m_s`, `gamma`, `mu0`; defaults 1 m, 1 kg m⁻³, 1 m s⁻¹, 1.5 m s⁻¹, 5/3).

| Factory | Problem |
|---|---|
| `MakeRestGas(b)` | Uniform gas at rest, no field |
| `MakeUniformAxialField(b)` | Uniform B_z = √(μ0ρ) v_A at rest |
| `MakeTorsionalWave(p)` | δv_φ = ε v_A (R/r_max) cos[k(z − v_A t)], δB_φ = −√(μ0ρ) δv_φ on the axial field; the exterior states are the analytic wave |
| `MakeFluxLoop(p)` | Compact poloidal loop Ψ = A (R/a)² (1 − s²)^m carried along z at `vz_m_s` (use with `freeze_fluid`) |
| `MakeMagneticRing(p)` | Gaussian overpressure ring on the axial field (proposal B2) |
| `MakeProblem("magnetic-ring-1")` | The allowlisted ring profile with the frozen numbers of B2 |

None of them starts from a shock jump.

### 11.8 Worked example

The program below compiles against the library (it is not part of the test suite and has not been run; see §11.1).

```cpp
#include <cstdio>
#include <utility>

#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_restart.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/meridian.hpp"

using namespace AMPS::MHD;

static int Report(const Error& e) {
  std::fprintf(stderr, "%s\n", e.Describe().c_str());
  return 2;
}

int main() {
  // 1. Mesh: the full shell 1 m <= r <= 2 m with both poles, 128 x 256 cells.
  MeridianMeshSpec spec;
  spec.r_min_m = 1.0;
  spec.r_max_m = 2.0;
  spec.nr = 128;
  spec.ntheta = 256;
  auto mesh = MeridianMesh::Create(spec);
  if (!mesh.ok()) return Report(mesh.error());

  // 2. Problem: an allowlisted profile of the pack (analytic data only).
  auto problem = Meridian::MakeProblem("magnetic-ring-1");
  if (!problem.ok()) return Report(problem.error());

  // 3. Options: the default scheme; the face solver is chosen by name.
  auto face = FindFaceSolver("hlld");
  if (!face.ok()) return Report(face.error());
  MeridianOptions opt;
  opt.face.solver = face.value();
  opt.face.gamma = 5.0 / 3.0;
  opt.face.mu0 = kMu0;

  auto made = MeridianSolver::Create(mesh.value(), problem.value(), opt, 0.0);
  if (!made.ok()) return Report(made.error());
  MeridianSolver solver = std::move(made).value();

  // 4. Advance.  On failure the last accepted state is still in place.
  const Status st = solver.AdvanceTo(0.05);
  if (!st.ok()) {
    std::fprintf(stderr, "stopped at t = %.17g s: %s\n", solver.solution().time_s, st.error().Describe().c_str());
    return 1;
  }

  // 5. Inspect: ledger, flux imbalance, counters.
  const MeridianLedger ledger = solver.Ledger();
  const FluxImbalance imbalance = solver.Imbalance();
  std::printf("steps %llu, rejected attempts %llu, HLL substitutes %llu\n",
              static_cast<unsigned long long>(solver.counters().steps),
              static_cast<unsigned long long>(solver.counters().halvings),
              static_cast<unsigned long long>(solver.counters().face_fallbacks));
  std::printf("energy ledger residual %.3e J on a scale of %.3e J\n", ledger.etot.residual, ledger.etot.scale);
  std::printf("largest flux imbalance %.3e Wb (mesh scale %.3e Wb)\n", imbalance.max_abs_Wb, imbalance.max_unsigned_Wb);

  // 6. Keep a restart record of the accepted state.
  const Status wr = WriteRestartFile("ring.rst", solver.Snapshot());
  if (!wr.ok()) return Report(wr.error());
  return 0;
}
```

Link with `amhd_problems amhd_solver amhd_common`. `amhd-run` runs the stage A problems from a deck ([Section 11.11](#1111-two-dimensional-runs-with-amhd-run)) and, in a build with `AMHD_SOLAR=1`, the cap of stage B ([Section 12.9](#129-running-a-cap-with-amhd-run)).

### 11.9 The archive and the independent references

- **Archive `amhd-series-1`** (`archive/`, own `README.md`): format codec, read-only reader, transactional writer and `amhd-inspect`. It is built with the library and has its own tests (group `archive`). The stage A path does not write it; the cap path of stage B writes it from the solver ([Section 12.10](#1210-the-series-archive-of-a-cap-run)).
- **Geometry oracle** (`reference/geometry/`): high-precision quadrature of ring measures, flux functions and the torsional wave. It judges the mesh rows.
- **Cylindrical ring reference** (`reference/cylindrical/`): an independent cylindrical (R, z) calculation of the magnetic ring with its own refinement and domain study (group `reference-ladder`, fixture `amhd_cyl_ladder`). It judges the ring rows.

`reference/` includes nothing from the solver, the packs, the analysis, the tests or the archive.

### 11.10 Verification: the group `meridian`

The fifth group, `meridian`, follows the protocol of [Section 7](#7-verification-system): an inventory (`tests/expected/meridian.txt`, 78 named rows, six of them of class `LIMITATION`, and 3 diagnostic prefixes), a begin fixture, row-writing tests and a receipt.

| Test | Program | Rows | Runs the 2-D solver |
|---|---|---|---|
| `meridian.kernel` | `tests/test_meridian_kernel.cpp` | `mesh.*` (17), `induction.*` (7) | no |
| `meridian.solver` | `tests/test_meridian_solver.cpp` | constant state, one-dimensional limits, four-state corner, degeneracy replay, faults, rejection, restart, tags (23) | yes |
| `meridian.balance` | `tests/test_meridian_runs.cpp --only balance` | `balance.*` (7) | yes |
| `meridian.torsional` | `… --only torsional --expected-fail …` | `wave.torsional.*`, `wave.fault.no_lever_arm` (7, and 2 diagnostics) | yes |
| `meridian.loop` | `… --only loop --expected-fail …` | `wave.loop.*`, two fault rows (5, and 2 diagnostics) | yes |
| `meridian.ring` | `… --only ring` | `ring.*` (12, and trend diagnostics) | yes |
| `meridian.ring_solar_off_build` | `tests/ring_solar_off_digest.sh` | none (fixture for `ring.solar_disabled_build`) | yes |

`meridian.ring` needs the fixture `amhd_cyl_ladder`, so the runner first runs the reference ladder (about ten minutes), and the fixture `amhd_ring_solar_off`, which builds a second tree with the library's makefile and `AMHD_SOLAR=0` (`tests/ring_solar_off_digest_make.sh`).

**Running the group.** The gates were approved on 20 December 2026 (DECISIONS item 21), so the whole group may be run (the runner and the build of [Section 2.2](#22-build-and-test)):

```sh
"$job/amps" --build "$PWD/$job/build" --group meridian --output-on-failure
```

The evolution families take hours of serial time (the ring uses a 512 × 1,024 mesh twice). The kernel test alone is

```sh
"$job/amps" --build "$PWD/$job/build" --test meridian.kernel
```

and its receipt then fails by design, because the solver rows are missing.

**Formal run.** `tests/run_stage_a.sh`, started from the AMPS root under `taskset` on two cores, makes a new job directory `test_output/axisymmetric_mhd/amhd-stage-a.XXXXXXXX`, records the source revision, the hash of every library file, the hash of the inventory, the digests of the runner and of the test table, the compiler and make, builds with the library's makefile, and runs the groups `reference`, `reference-ladder`, `archive`, `general` and `meridian` with the runner. Before the group `meridian` it runs the group `run2d` ([Section 11.11.9](#11119-tests)) as a supporting step and counts its check lines by status, read from the logs of its tests; that group has no receipt and no inventory. It records every exit code and interprets none. The current run of 20 December 2026 was made with CMake and CTest and took 1 h 47 min on two cores; the make form of the script reproduced it on 27 December 2026 (DECISIONS item 60); the torsional-wave test alone takes about 80 minutes. Since the ring test requires the reference ladder as a fixture, the group also starts the four ladder runs itself when they have not run in the same build tree.

**A change of any gate, row or fixture needs a versioned decision** (item 21). A failing row is reported as FAIL and analysed; the gate is not touched.

**Accepted limitations of stage A** (the owner's decision, DECISIONS item 29, after the formal run of 20 December 2026). Six rows failed and stay FAIL on record. Their gates are unchanged. The inventory lists them with the class `LIMITATION`, so the receipt reads "PASS WITH 6 ACCEPTED LIMITATIONS" and never a plain PASS, and it fails if one of them stops failing. As in part 1 ([Section 7.3](#73-inventories-and-status-vocabulary)) the rows are named twice: the two tests that write them receive `--expected-fail` and exit 0 only when exactly those rows fail and no row is SKIP or ERROR.

| Row | Measured | Gate (unchanged) |
|---|---|---|
| `wave.loop.order.plus`, `wave.loop.order.minus` | 1.676 and 1.753 on the mesh pair 64×128 to 128×256 (1.895 and 1.832 on the next pair) | ≥ 1.8 on both pairs |
| `wave.torsional.order` | 1.758 on the same pair (1.895 on the next) | ≥ 1.8 on both pairs |
| `wave.fault.wrong_emf_sign`, `wave.fault.no_lever_arm` | each fault is caught; the row also requires the order without the fault to pass | faulted < 1.8 and clean ≥ 1.8 |
| `wave.torsional.angular_momentum` | 7.0e-3 of the exact amplitude on 256×512 | ≤ 1e-3 |

What the limitation means for a user: with the monotonized-central limiter that the proposal prescribes, a smooth wave resolved as coarsely as on the 64×128 mesh of these tests converges with an order near 1.7, and the order approaches 2 only on finer meshes (1.99 and 2.00 for the loop one level beyond the ladder). Second-order convergence must therefore be measured on the meshes of an application, not assumed. The net angular momentum of a torsional wave carries the truncation error of the mesh (0.70% of the net amplitude on 256×512, falling with order 1.98).

**Polar regularity** (`wave.torsional.polar_regularity`, added by DECISIONS item 29). For every cell the error of the regular variable B_φ/R is |A_Fφ − Fφ,exact| / (⟨R⟩ A_φ). The row takes the mean of that error over the two cell columns next to each pole, divides it by its mean over the whole mesh, and requires the largest of the three meshes to be at most 1. It guards the lever-arm correction of DECISIONS item 27: before that correction the ratio was 7, 20 and 58 on the three meshes, afterwards 0.29, 0.27 and 0.26. The gate was set after these values were known, so the row is a regression guard and not an independent proof.

Each test file states, in its opening comment, the contract of every row: fixture, oracle, norm, gate and source in the proposal. Gates and fixtures are recorded in DECISIONS item 21 and its amendments. The references inside the test files were checked against the planar kernel, the packs and the mesh routines without creating a solver object; the probes and their outputs are kept under `test_output/axisymmetric_mhd/part2-stage-a/development-20261219/probes/`. The first runs of the solver tests, with the three rows that failed on the ledger scale and the correction that followed (DECISIONS item 25), are under `test_output/axisymmetric_mhd/part2-stage-a/development-20261220/`.

### 11.11 Two-dimensional runs with `amhd-run`

**EXPERIMENTAL**, like the rest of this chapter. The `amhd-run` driver of [Chapter 6](#6-the-amhd-run-driver) has a second path, for the stage A problems on the spherical-meridian mesh. In a build with `AMHD_SOLAR=1` it also has a third path, for the cap of stage B, which [Section 12.9](#129-running-a-cap-with-amhd-run) describes; this section describes the second path. Its runs are not verification evidence, and its tests are outside every receipt group. Statements marked *proposed* are choices made in the code that the owner has not approved; [Section 11.11.10](#111110-choices-that-await-the-owner) lists them together (DECISIONS item 28).

#### 11.11.1 What the program does

`amhd-run` has two paths, and a third, the cap path of stage B, in a build with `AMHD_SOLAR=1`. The value of `problem` in the deck selects the path and the deck schema.

| `problem` | Path | Geometry the deck must state |
|---|---|---|
| `planar-step`, `planar-piston` | planar column (part 1) | `planar` |
| `magnetic-ring-1` | meridian solver, pack `magnetic_ring` | `spherical-axisymmetric` |
| `axial_wave/uniform-axial-field`, `axial_wave/rest-gas`, `axial_wave/torsional-wave`, `axial_wave/flux-loop` | meridian solver, pack `axial_wave` | `spherical-axisymmetric` |
| `solar-cap-1` | cap path of stage B, pack `wind` with the driver; only with `AMHD_SOLAR=1` ([Section 12.9](#129-running-a-cap-with-amhd-run)) | `spherical-axisymmetric` |

Every other problem is refused with exit status 2. A geometry that does not belong to the problem is refused by the strict parser, because each schema admits one geometry only.

*Proposed:* the four `axial_wave` tokens are enabled by a list inside `apps/run_meridian.cpp`. They are the names the pack gives its problems (`MeridianProblem::Name()`). The pack's own allowlist (`Meridian::AllowedProblems()`) names only the versioned profile `magnetic-ring-1` and was not changed. Whether the four belong in it is the pack owner's decision.

The line that states the problem is found with the white-space rules of the strict parser (space, tab, vertical tab, form feed and carriage return around the line, the key and the value), so a `problem` line that the parser accepts selects the same problem.

Command line:

```text
amhd-run --input DECK --output DIR
         [--max-outputs N] [--restart BUNDLE --restart-identity HEX]
```

Every option takes one value and may be given once. The three options in brackets exist for the meridian path and for the cap path of stage B; the planar path refuses them. The option `--compare-columns` exists for the cap path only ([Section 12.9.2](#1292-command-lines)); the meridian path refuses it with exit status 2.

`DIR` must not exist. Its last component is created with one exclusive `mkdir`: a directory, a file or a link of that name is the refusal (exit status 3), and of two invocations with the same `--output` only one proceeds. Parent directories that are missing are created.

#### 11.11.2 Deck keys of the meridian path

The deck is the strict `key=value` file of [Section 4.8](#48-amps_mhdconfighpp-the-strict-configuration-parser-appendix-b1) with `schema=amhd-run-1`. An unknown key, a missing required key, a key whose name does not end in its unit, and a value outside its range are refused with exit status 2, and the message names the key.

"Fixed" means: the named profile `magnetic-ring-1` supplies the value. The key appears in `resolved.txt` with that value, and a deck that states another value is refused. "Required" means the deck must state it. Otherwise the default is given.

| Key | Unit | Range | `axial_wave/*` | `magnetic-ring-1` |
|---|---|---|---|---|
| `schema` | – | `amhd-run-1` | required | required |
| `problem` | – | a token of Section 11.11.1 | required | required |
| `geometry` | – | `spherical-axisymmetric` | required | required |
| `frame` | – | `controlled-inertial` | required | required |
| `nr`, `ntheta` | – | 2 to 1048576 each; `nr` × `ntheta` at most 16777216 | required | required |
| `r_min_m`, `r_max_m` | m | > 0, and `r_min_m` < `r_max_m` | required | fixed 1 and 2 |
| `r_spacing` | – | `uniform`, `log` | default `uniform` | fixed `uniform` |
| `theta_min_rad` | rad | 0 to π | default 0 | fixed 0 |
| `theta_max_rad` | rad | 0 to π, above `theta_min_rad` | default π | fixed π |
| `gamma` | – | above 1, at most 10 | required | fixed 5/3 |
| `solver` | – | a registered face solver (`hll`, `hlld`) | default `hlld` | default `hlld` |
| `reconstruction` | – | `constant` (order 1), `mc` (order 2) | default `mc` | default `mc` |
| `integrator` | – | `ssprk2` | default `ssprk2` | default `ssprk2` |
| `cfl` | – | above 0, at most 1 | default 0.35 | default 0.35 |
| `max_halvings` | – | 0 to 30 | default 8 | default 8 |
| `start_s` | s | 0 | default 0 | default 0 |
| `stop_s` | s | > 0 | required | fixed 0.1 r0 / sqrt(a² + v_A²) = 0.055470019622522918 |
| `output_stride_s` | s | > 0; at most 10000 outputs | required | default `stop_s` |
| `rho_kg_m3` | kg m⁻³ | > 0 | required | fixed 1 |
| `sound_m_s` | m s⁻¹ | > 0 | required | fixed 1.5 |
| `alfven_m_s` | m s⁻¹ | > 0 | required for `uniform-axial-field` and `torsional-wave`; not a key of the other two | fixed 1 |
| `wave_amplitude` | – | any finite number | `torsional-wave` only, required | not a key |
| `wavenumber_rad_m` | rad m⁻¹ | > 0 | `torsional-wave` only, required | not a key |
| `loop_amplitude_Wb` | Wb | any finite number | `flux-loop` only, required | not a key |
| `loop_axis_distance_m` | m | ≥ 0 | `flux-loop` only, required | not a key |
| `loop_height_m` | m | any finite number | `flux-loop` only, required | not a key |
| `loop_radius_m` | m | > 0 | `flux-loop` only, required | not a key |
| `loop_exponent` | – | 3 to 16 | `flux-loop` only, required | not a key |
| `loop_speed_m_s` | m s⁻¹ | any finite number | `flux-loop` only, required | not a key |
| `r0_m` | m | – | not a key | fixed 1 |
| `ring_amplitude` | – | – | not a key | fixed 0.2 |
| `ring_axis_distance_m`, `ring_height_m`, `ring_sigma_m` | m | – | not a key | fixed 1.4, 0.5, 0.04 |

Meaning of the problem keys (formulas in `amps_mhd/problems/meridian.hpp`):

- `wave_amplitude` is the amplitude of v_φ in units of v_A at cylindrical radius `r_max_m`. `wavenumber_rad_m` is the wavenumber k along the axis. The period is 2π / (k v_A).
- `loop_amplitude_Wb` is A, `loop_axis_distance_m` and `loop_height_m` are the centre (R₀, z₀), `loop_radius_m` is the support radius a, `loop_exponent` is m, and `loop_speed_m_s` is the translation speed v_z of the flux loop.

The cell count. *Proposed value:* `nr` × `ntheta` may not exceed 2²⁴ = 16777216 cells (`kMaxCells` in `apps/run_meridian.cpp`). The bound limits resources and says nothing about physics. It is 32 times the finest mesh the proposal names for this solver (512 × 1024). A run of 256 × 512 cells was measured at about 1.2 kB of memory and 72 bytes of restart record per cell, which puts a run at the bound near 20 GB of memory and 1.2 GB per output. A deck above the bound is refused with exit status 2. A deck below it that the machine cannot hold ends with exit status 3 (Section 11.11.7).

What a deck cannot choose. These are derived and written to the manifest.

- Both radial boundaries are `exterior`: the problem's own analytic state.
- An angular boundary is `axis` exactly when its face lies on the polar axis (`theta_min_rad=0`, `theta_max_rad` equal to the binary64 value of π, which is the default). Otherwise it is `exterior`.
- A boundary that is not on the axis but closer to it than one angular cell width, (`theta_max_rad` − `theta_min_rad`) / `ntheta`, is `exterior` as well, because that is what the deck states. The program then prints one line on the error stream that names the key and the angle, for example `amhd-run: notice: theta_max_rad=3.1415926535897927 is not on the polar axis but closer to it than one angular cell width (0.13085802723290804 rad); the upper angular boundary is 'exterior', not 'axis'`. The run continues. A mistyped 0 or π looks exactly like this.
- There are no passive tags and no equilibrium subtraction.
- `axial_wave/flux-loop` always runs with the fluid held fixed (`freeze_fluid`), because the pack defines it as the kinematic induction problem.
- μ₀ is 1.25663706212e-6 H/m.

Keys of proposal Appendix B1 that this path does not have: `induction` (the solver has no separate choice: the edge voltage is built from the coefficients of the selected face solver) and `checkpoint_stride_s` (a restart bundle is written at every output). A deck that states either is refused as an unknown key.

Output times are `k * output_stride_s` for k = 1, 2, … while below `stop_s`, then `stop_s`. The integrator lands exactly on each. A multiple of the stride that equals the stop time up to rounding (within 1e-15 of it, relative) is not an output of its own: `stop_s=0.9` with `output_stride_s=0.3` gives three outputs, although 3 × 0.3 is 0.8999999999999999 in binary64. More than 10000 outputs are refused. This is the rule of the planar path; both paths call one function.

#### 11.11.3 Output files of a meridian run

All times are seconds since the start of the run. All quantities are SI.

| File | Content |
|---|---|
| `input.txt` | The input bytes, unchanged. |
| `resolved.txt` | The canonical resolved deck: every key, defaults and fixed values included. |
| `series.tsv` | One row per output time reached (and one row for the last accepted state of a refused run). Columns: `t_s`, `accepted_steps`, `rejected_attempts`, `solver_fallbacks`, `degenerate_limits`, `compatible_hll_edges`, `slope_reductions`, `last_dt_s`, `min_rho_kg_m3`, `min_p_Pa`, `min_internal_fraction`, `max_flux_imbalance`, `max_flux_drift`, then `residual_<q>` and `scale_<q>` of the conservation ledger for q = `mass_kg`, `pr_kg_m_s`, `ptheta_kg_m_s`, `lz_kg_m2_s`, `etot_J`, `flux_phi_Wb`. The counters are those of `MeridianCounters`; they are cumulative from the start of the run, also in a resumed run. |
| `restart/NNNNN/` | One sealed bundle of schema `amhd-restart-1` per output; `NNNNN` is the output number with five digits. `restart/00000/` is the initial state. See Section 11.11.5. |
| `restart/refused/` | Written only when the evolution is refused (exit status 1): the same kind of bundle for the last accepted state, marked `resumable=false`. |
| `restart.tsv` | One row per bundle written by this invocation: `output`, `t_s`, `directory` (relative to `DIR`), `identity` (64 hex characters). The first column is unique in the file. It is the number of outputs reached for a bundle taken at an output, and the word `refused` for the bundle `restart/refused`. |
| `manifest.txt` | See Section 11.11.4. |

No per-cell text profile is written. The per-cell data are in the restart bundles. The five files of a bundle of a 32 × 64 mesh total 152528 bytes (measured), about 74 bytes per cell.

**No series archive `amhd-series-1` is written.** The schema requires the records `region`, `valid` and `flags` in every cut, and the production writer refuses a cut without them. The stage A solver has no region classifier, no validity mask and no per-cell flag record, and no value is invented for them. The manifest states this (`series_archive=not-written`). `amhd-inspect` therefore has nothing to inspect in the output of a stage A run.

#### 11.11.4 Manifest

`manifest.txt` is `key=value` text. Its schema token is `amhd-run-manifest-3` in all three paths; a run on several processes writes `amhd-run-manifest-4` ([Section 11.11.11](#111111-several-processes)). Version 1 had no entry for the class of the initial data; version 2 added the keys below; version 3 adds the value `unclassified` (DECISIONS item 29).

Keys added to the planar manifest, after `flux_correction_faces_corrected`:

| Key | Value | Runs |
|---|---|---|
| `initial_data_contain_shock_jump` | `true`, `false` or `unclassified` | all (`unclassified` for `planar-piston` with a ramp only) |
| `limitation_label` | `none`, or one of the two labels below | all |
| `piston_ramp_s` | the ramp time of the deck [s], written with `%.17g` (for example `40`, `1.0000000000000001e-09`) | `planar-piston` only |
| `piston_ramp_rule` | `every-run-labelled` | `planar-piston` only |

`mu0_H_m` is `1.25663706212e-6` in all three paths, the text the planar manifest has always had.

Label of a run whose initial data contain a shock jump (*proposed wording*, composed from DECISIONS item 19 and the receipts; no label text existed before):

```text
ACCEPTED LIMITATION: a shock started from a jump in the initial data is outside the qualified scope (DECISIONS.md item 19)
```

Label of a piston run with a ramp (*proposed wording*; that every piston run carries a label is the owner's decision, DECISIONS item 29):

```text
NOT CLASSIFIED: a piston with a ramp is inside the qualified scope only if the ramp drives the shock smoothly, and no approved rule decides that from the ramp time (DECISIONS.md items 19 and 29)
```

How the answer is found:

- Meridian path: `MeridianProblem::InitialDataContainJump()` of the pack. Every stage A pack answers `false`.
- Cap path of stage B: `false` with `drive=none`; `unclassified` with the second label for every driven run ([Section 12.9.5](#1295-manifest)).
- `planar-step` (*proposed rule*; the planar pack has no function that answers the question): `false` when the two states are equal or differ in density alone (the contact that item 19 keeps in scope); `true` for every other difference, in pressure, in any velocity component or in any transverse field component. The Riemann problem is not solved, so a step that opens into rarefactions only is labelled too. The label may be carried without need; it is not omitted.
- `planar-piston` (**decided**, DECISIONS item 29: every piston run carries a label until a threshold for the ramp time is set): `true` with the label of a jump when `ramp_s` is 0 (the sudden start); `unclassified` with the second label for **every** positive `ramp_s`. No ramp is recorded as `false`. The reason is measured: a ramp of 1e-9 s is the sudden start in effect. In the deck `examples/planar-piston-ramp.in` it changes no value of the four profiles by more than 4 × 10⁻¹⁰ of the largest value of its column (measured twice independently on 20 December 2026: 3.6 × 10⁻¹⁰; `test_output/axisymmetric_mhd/part2-stage-a/development-20261220/verify-run2d/piston-tiny-ramp.log`). How long a ramp must be before the shock counts as smoothly driven is a decision about the qualified scope and belongs to its owner; the program does not invent a threshold. The second label says that the question is open, not that the run is outside the scope: the qualified smooth piston of proposal §9.3 carries it as well. Every piston manifest records `piston_ramp_s` and `piston_ramp_rule`, so that a run can be judged again when a threshold exists.

Keys of the meridian manifest, in file order:

| Key | Value |
|---|---|
| `schema` | `amhd-run-manifest-3` |
| `problem`, `problem_name` | the deck token; the name of the pack's object |
| `geometry` | `spherical-axisymmetric` |
| `input_sha256`, `resolved_sha256` | SHA-256 of `input.txt` and of `resolved.txt` |
| `executable`, `executable_sha256` | path and SHA-256 of the running program |
| `mu0_H_m` | `1.25663706212e-6` |
| `solver`, `solver_description` | the face solver |
| `flux_correction` | `none` (no stage-flux correction exists in two dimensions) |
| `boundary_inner`, `boundary_outer`, `boundary_lower`, `boundary_upper` | the derived boundary kinds |
| `freeze_fluid` | `true` for the flux loop, otherwise `false` |
| `initial_data_contain_shock_jump`, `limitation_label` | as above |
| `geometry_digest` | digest of the face coordinates (Section 11.11.5) |
| `series_archive`, `series_archive_reason` | `not-written` and the reason |
| `resumed_from`, `resumed_from_identity` | the bundle a resumed run started from, or `none` |
| `first_output` | number of outputs that existed when this invocation started (0 for a new run) |
| `outputs_reached`, `outputs_total` | how far the run got; the length of the schedule |
| `run_complete` | `true` when `outputs_reached` equals `outputs_total` |
| `restart_bundles_written` | bundles written by this invocation |
| `last_restart_directory`, `last_restart_identity` | the bundle of the last output reached by this invocation, or `none` |
| `refused_state_directory`, `refused_state_identity` | `restart/refused` and its identity after a refused evolution, otherwise `none` |
| `scope` | `stage A, EXPERIMENTAL: non-solar meridian packs (DECISIONS.md items 20-22); serial; offline` |
| `exit_status`, `failure` | 0 or 1; the reason of a refusal, otherwise empty |

#### 11.11.5 The restart payload `amhd-restart-1`

One sealed bundle of the archive layer (written with `BundleWriter`, read with the read-only `Bundle`):

| File | Content |
|---|---|
| `config.txt` | the resolved deck of the run, byte for byte |
| `record.bin` | `u8` array: the bytes of `EncodeRestart(MeridianSolver::Snapshot())`, unchanged. Their layout is defined in `amps_mhd/meridian_restart.hpp` only. |
| `index.tsv`, `restart.txt`, `SEALED` | inventory, root metadata, seal (bundle rules of the archive) |

Keys of `restart.txt` (closed set of 14: an unknown or a missing key is refused):

| Key | Meaning |
|---|---|
| `schema`, `index_digest` | bundle rules |
| `config_digest` | SHA-256 of `config.txt` |
| `executable_sha256` | SHA-256 of the program that wrote the record |
| `record_digest` | `RestartDigestHex` of `record.bin` |
| `geometry_digest` | SHA-256 of `"amhd-geometry-digest-1\n"`, the geometry kind (1 spherical), and the radial and angular face coordinates, each array preceded by its count |
| `field_digest` | SHA-256 of `"amhd-field-digest-1\n"`, the generation, the clock, and the arrays `mass`, `pr`, `ptheta`, `lz`, `etot`, the four tag masses, `flux_r`, `flux_theta`, `flux_phi`, each preceded by its count |
| `time_s` | clock of the accepted state [s], 17 significant digits |
| `generation` | number of accepted steps |
| `output_cursor`, `outputs_total` | outputs reached when the record was taken; outputs of the complete run |
| `next_knot_s` | the next output time [s], or `none` in the last bundle of a complete run |
| `resumable` | `true` for a record taken at an output (and for the initial state); `false` for the record of a refused run. A resume from `false` is always refused. |
| `partition` | How the run that wrote the record was computed (the "partition identities" of C5). `serial-one-process`: on one piece. `decomposed-whole-mesh`, since step MP3: on several pieces in several processes, or as the continuation of such a run; the record is the whole mesh all the same, gathered on the root. Both are read, and a run may be continued on any number of processes. Any other token is refused as unsupported. |

In both digests integers are unsigned 64-bit little-endian and numbers are the eight bytes of the binary64 value, little-endian. The identity of a bundle is the SHA-256 of `restart.txt`. (*proposed*: the content rules of a restart payload were left open by `archive/README.md`; these are the rules chosen here.)

The schema token was not changed when `resumable` and `partition` were added on 20 December 2026: bundles written by an earlier build of that day are refused for the two missing keys.

#### 11.11.6 Stopping and resuming

`--max-outputs N` stops a run cleanly after N outputs of this invocation. The exit status is 0 and the manifest has `run_complete=false`.

To resume, give the bundle and its identity. The identity is in `restart.tsv` and in the manifest of the run that wrote the bundle.

```text
amhd-run --input DECK --output NEW_DIR --restart OLD_DIR/restart/00001 --restart-identity HEX
```

The resumed run writes into a new directory. Its `series.tsv` and `restart.tsv` hold the later outputs only. With one process the resumed run repeats the uninterrupted run bit for bit: the record bytes and the bundle identities of the later outputs are the same.

**Limit of "bit for bit".** The identity that is compared at a resume covers the executable file. It does not cover the shared libraries the executable loads: `amhd-run` links the C mathematical library and the C++ runtime dynamically. A resume on a host, or after a system update, whose shared mathematical library returns other last bits passes every check below and need not be bitwise identical. The tests compare runs made on one host in one session.

A resume is refused with exit status 2 and no output directory when

- the identity is not the identity of the bundle, or a file of the bundle is damaged or truncated;
- the bundle is marked `resumable=false`. This is the bundle `restart/refused` of a refused run. The mark is needed: when the refusal comes on the first step after an output, the record has the clock, the generation and the cursor of the resumable bundle of that output, and nothing else tells the two apart;
- `--output` names the bundle directory or a place inside it. A sealed bundle is never written into: an extra entry in its tree makes it unreadable. The two paths are compared in canonical form (symbolic links and `..` resolved);
- the program is not the one that wrote the bundle (`executable_sha256` differs; *proposed*: this is the strict reading of "Reject altered source history" in C5);
- the resolved deck differs from `config.txt` of the bundle in any key (the message names the first key that differs);
- the mesh built from the deck has other face coordinates;
- the record does not lie on the output schedule of the deck;
- the bundle is the last output of a complete run;
- `MeridianSolver::Restore` refuses the record (its own identity block is compared field by field).

A bundle directory that does not exist or cannot be read is exit status 3.

After `Restore` the program compares the field digest of the restored state with the bundle once more. With the present `Restore`, which takes the recorded state over unchanged, this comparison cannot fail and no test makes it fail. It is a guard against a later change of `Restore`, not a working check.

#### 11.11.7 Failure behaviour

| Exit status | Meaning | What exists afterwards |
|---|---|---|
| 0 | The schedule was completed, or `--max-outputs` was reached. | Complete output directory. |
| 1 | The solver refused to continue (for example exhausted retries). | `series.tsv` has a row for the last accepted state, `restart/refused/` holds that state with the reason of the rejected candidate and the unadvanced clock (`resumable=false`), `restart.tsv` lists it under `refused`, and the manifest has `exit_status=1` and `failure`. |
| 2 | Invalid or unsupported deck, command line or restart. | No output directory. |
| 3 | The system refused a resource: the file system refused an operation, the output directory (or a file of that name) exists, the restart bundle cannot be read, the program cannot read its own file to compute its hash, or memory ran out. | See below. |

Exit status 3 in detail:

- An existing directory or file named by `--output` is untouched. The message keeps the reason the operating system gave.
- Memory. Both paths run inside one handler for `std::bad_alloc` and print `amhd-run: out of memory (std::bad_alloc): …`. Both allocate the storage of the run (mesh and solver, or the planar column) before they create the output directory, so a deck that is too large for the machine leaves no output directory. If memory runs out later, during the evolution, the directory keeps what was complete at that moment and has no manifest. Nothing is removed: the sealed bundles of earlier outputs remain valid restart points.
- After a write failure during the run the directory is incomplete and has no manifest. If the bundle `restart/refused` of a refused run cannot be written, the reason of the refusal is printed on the error stream before the write failure is reported, because no manifest will carry it. This last case was verified by reading the code only; no test produces it.

Nothing is repaired, clipped or defaulted. A bundle appears under its name only when it is complete.

#### 11.11.8 Worked example

Run from the library root with the program of the build tree. The numbers below were produced on 20 December 2026 (`test_output/axisymmetric_mhd/part2-stage-a/development-20261220/agent-run2d/logs/worked-example-3.log`).

```text
amhd-run --input examples/meridian-magnetic-ring.in --output ring
```

The deck has seven keys: `schema`, `problem=magnetic-ring-1`, `geometry`, `frame`, `nr=32`, `ntheta=64`, `output_stride_s=0.02`. The exit status is 0. `ring/` holds `input.txt`, `resolved.txt`, `series.tsv`, `restart.tsv`, `manifest.txt` and `restart/00000` to `restart/00003`. The outputs are at 0.02 s, 0.04 s and 0.055470019622522918 s, after 6, 12 and 16 accepted steps with no rejected attempt. The manifest has `initial_data_contain_shock_jump=false`, `limitation_label=none`, `series_archive=not-written`, `outputs_reached=3`, `outputs_total=3`, `run_complete=true`.

Stop after the first output and resume:

```text
amhd-run --input examples/meridian-magnetic-ring.in --output ring-a --max-outputs 1
amhd-run --input examples/meridian-magnetic-ring.in --output ring-b \
         --restart ring-a/restart/00001 \
         --restart-identity "$(awk -F'\t' '$1 == "1" {print $4}' ring-a/restart.tsv)"
cmp ring/restart/00003/record.bin ring-b/restart/00003/record.bin
```

Both runs exit with status 0, `cmp` reports no difference, and the last line of `ring/restart.tsv` and of `ring-b/restart.tsv` carries the same identity. The first column of `restart.tsv` is a key: `"1"` selects the bundle of output 1 and nothing else. After a refused run the row of `restart/refused` has `refused` in that column.

The three example decks of the meridian path:

| Deck | Content |
|---|---|
| `examples/magnetic-ring-1.in` | The deck of proposal Appendix B2, exactly: six keys, 256 × 512 cells, one output at the stop time. Measured once on one loaded core: exit status 0, 113 accepted steps, 28.9 s wall time, 157 MB resident memory, two bundles with records of 9456901 bytes each (`test_output/axisymmetric_mhd/part2-stage-a/development-20261220/agent-run2d/logs/b2-deck-run-2.log`). |
| `examples/meridian-magnetic-ring.in` | The same profile on 32 × 64 cells with three outputs; runs in about a second. |
| `examples/meridian-torsional-wave.in` | Pack `axial_wave`, 32 × 64 cells, a quarter period, two outputs. It states every key explicitly. |

#### 11.11.9 Tests

Group `run2d` (program `amhd-test-run-meridian`, source `tests/test_run_meridian.cpp`). The group is outside every receipt group and has no inventory under `tests/expected`. A group name is exact, so `--group meridian` does not select these tests.

```text
"$job/amps" --build "$PWD/$job/build" --group run2d
```

| Test | What it checks |
|---|---|
| `run2d.deck` | accepted decks of all five problems, the B2 constants in the resolved deck, the mesh keys, the refusals (also the cell count and the number of outputs), the output directory (existing directory, existing file, new parents, both paths), the white space of the problem line, the notice for a boundary that just misses the axis, memory that runs out (both paths), the output schedule |
| `run2d.manifest` | the class of the initial data and its label in both paths; the piston cases, which follow the rule of DECISIONS item 29; the schema token; boundaries, solver, geometry digest and μ₀ of the meridian manifest; the statement that no series archive was written |
| `run2d.restart` | stop and resume bit for bit (on one host, see the limit in Section 11.11.6) for six runs (ring, wave, sector with logarithmic spacing, flux loop, another solver and order with one retry, a run with rejected steps); each against the solver set up in the test without the driver; `series.tsv` against the restart record of the same output; changed decks; damaged bundles; another executable; an output directory inside the bundle; the record of a refused run between two outputs and on an output time |
| `run2d.payload` | the documented format of `amhd-restart-1`: digests, closed key set, `resumable`, `partition`, self-consistency, belonging to a run |
| `run2d.examples` | the three example decks run to completion; `magnetic-ring-1.in` is the six lines of Appendix B2 (this test takes about half a minute) |

The wave and loop decks of the tests give every key a value that is not the default of the pack or of the solver, so that a key the driver failed to pass on changes the run.

The piston cases of `run2d.manifest` are named `manifest.piston_rule.*`. They require the label of a jump for the sudden start and the second label for a ramp of 1e-9 s and of 40 s alike.

Every check prints one line `PASS` or `FAIL` with the measured and the expected value, and each family ends with a `SUMMARY` line. Nothing is skipped. The program returns 1 when a check fails. If the test program itself fails (an exception of the standard library, for example over a file that a broken `amhd-run` did not write), it prints one line `ERROR` and returns 3; the checks after that point were not run.

Results are in `STATUS.md`: the counts of the last run, the comparison of the planar outputs with the qualified part-1 program, and the record of 58 deliberately broken copies of the driver, each of which these checks catch. They are outside every receipt group. The formal stage A script (`tests/run_stage_a.sh`) runs the label as a supporting step and records its counts (197 PASS in the current formal run of 20 December 2026); they are never part of a receipt verdict.

#### 11.11.10 Choices that await the owner

Each of these is a choice made in the code, not an approved decision (DECISIONS item 28). Each is one constant or one small function. The rule for `planar-piston` is no longer among them: the owner decided it (DECISIONS item 29).

| Item | Where | What is proposed |
|---|---|---|
| Wording of the two labels | `kLimitationInitialJump`, `kLimitationUnclassifiedRamp`, `apps/run_shared.hpp` | the texts in Section 11.11.4 |
| Manifest schema token | `kManifestSchema` and `kManifestSchemaProcesses`, `apps/run_shared.hpp` | `amhd-run-manifest-3`; `amhd-run-manifest-4` for a run on several processes |
| Rule for `planar-step` | `StepContainsShockJump`, `apps/run.cpp` | no jump for equal states and for a density step alone; a jump otherwise |
| The four `axial_wave` tokens | `MeridianProblems()`, `apps/run_meridian.cpp` | enabled in the application; the pack's allowlist names only `magnetic-ring-1` |
| Largest cell count | `kMaxCells`, `apps/run_meridian.cpp` | 2²⁴ cells |
| Same executable at a resume | `CheckRestartPayload`, `src/meridian_output.cpp` | a resume by another executable file is refused |
| Content of a restart payload | `amps_mhd/meridian_output.hpp` | the key set of Section 11.11.5, the two digests, the tokens `true`, `false`, `serial-one-process`, `decomposed-whole-mesh` |
| A bundle at every output | `apps/run_meridian.cpp` | no separate checkpoint stride |

#### 11.11.11 Several processes

**EXPERIMENTAL; development evidence only.** Built with `AMHD_MPI=1`, `amhd-run` is an MPI program for the meridian path and for the cap path ([Section 12.9](#129-running-a-cap-with-amhd-run)):

```text
make -f src/models/axisymmetric_mhd/makefile AMHD_BUILD=<build-mpi> AMHD_MPI=1 -j 8 amhd-run
mpirun -np 4 <build-mpi>/amhd-run --input DECK --output DIR                 # four radial slabs
mpirun -np 4 <build-mpi>/amhd-run --input DECK --output DIR --grid 2x2      # two parts in radius, two in angle
```

- **The grid.** `--grid PRxPTHETA` cuts the mesh into PR parts in radius and PTHETA in angle, one piece for each process; processes beyond the pieces wait. Without it the mesh is cut into radial slabs, one for each process, but no more than `nr`/4. A part of a cut direction has at least four cells. A grid with more pieces than processes is refused.
- **Who does what.** The root process alone reads the deck and the restart bundle, writes every file and prints. Its command line counts. All processes end with the same exit status, that of [Section 11.11.7](#11117-failure-behaviour).
- **What the files contain.** The files of the run on one process, with these differences: the last digits of the ledger columns, and of what is formed from them, may differ when there is more than one piece; with more than one piece the bundles have `partition=decomposed-whole-mesh` and the cuts of a series the scope token `stage-B:experimental:decomposed:nonrotating`; and the manifest is of version 4. States, times, counters and digests of the fields are the same bit for bit.
- **Resuming.** A bundle can be continued on any number of processes and with any grid, by the same executable. A run that continues a bundle with `partition=decomposed-whole-mesh` keeps that partition, the scope token of its series and the manifest of version 4, also in one piece on one process: its ledgers contain the sums of the cut run. A program built without MPI is another executable and refuses it.
- **Refused with exit status 2:** a planar deck on more than one process; `--grid` in a program without MPI; processes that do not run the same executable file.
- **Memory that runs out** in one process prints the message of [Section 11.11.7](#11117-failure-behaviour) and ends all of them with `MPI_Abort` and status 3. The partial directory of a series (`*.amhd-partial.*`) may then be left behind; no reader accepts it.

The manifest `amhd-run-manifest-4` is written by a run on several processes, and by a run on one process that continues a bundle with `partition=decomposed-whole-mesh`. It has every key of version 3 and, before `scope`:

| Key | Meaning |
|---|---|
| `mpi_processes` | Number of processes |
| `mpi_grid` | `PRxPTHETA` |
| `mpi_radial_cuts`, `mpi_angular_cuts` | First index of every part and the number of cells, separated by commas |
| `mpi_library` | Version text of the MPI library |
| `mpi_hosts` | The machine of every process, in their order |
| `restart_partition` | `partition` of the bundles this run writes |
| `resumed_from_partition` | `partition` of the bundle it was resumed from, or `none` |

With several processes the `scope` says `N processes, M pieces, development evidence` where it says `serial` otherwise. On one process that continues a cut run it says `1 process, continues a run on several pieces, development evidence`.

A program built with `AMHD_MPI=1` runs without `mpirun` as well. On one process its files are those of the program without MPI, but for what names the build.

### 11.12 Not implemented in stage A

- Writing the series archive `amhd-series-1` from the solver. The schema requires the records `region`, `valid` and `flags` in every cut; the stage A solver has no region classifier, no validity mask and no per-cell flag record, and no value is invented for them ([Section 11.11.3](#11113-output-files-of-a-meridian-run)). The restart record is written as an archive payload.
- A rule that says how long a piston ramp must be before a shock counts as smoothly driven ([Section 6.4](#64-outputs-all-in-dir)). Until the owner sets one, every piston run is labelled (DECISIONS item 29).
- The record of the provisional against the staggered magnetic energy (proposal §6) **does not apply to this scheme** (the owner's decision, DECISIONS item 29). The proposal asks for the difference between the magnetic energy of a provisional cell update and that of the staggered update. This solver has no provisional cell update ([Section 11.2](#112-the-discrete-model)): the poloidal face fluxes and the toroidal cell flux are the only magnetic unknowns, the poloidal cell field is the volume mean implied by the face fluxes, and the total energy is advanced by its own conservative flux without a correction or a reset of the pressure. The quantity the record would hold is therefore not defined. What stands in its place is the energy line of the conservation ledger, which is gated in every run.
- Gravity, heating, potential and source callbacks, the wind, the cap, matched columns, shock and contact tracking: stage B.

---

## 12. Part 2, stage B: the solar packs, the cap run, tracking and the series archive (EXPERIMENTAL)

### 12.1 Status and scope

**Everything in this chapter is EXPERIMENTAL, and stage B is not qualified.** Stage B is the solar part of part 2. The owner approved its gates, its definitions and its 106 expected rows on 20 December 2026 (DECISIONS item 30). The row inventory `tests/expected/solar.txt` was frozen right after the approval, before any stage B code existed. On 22 December 2026, right after the owner approved DECISIONS item 35 and before any code of the shock-front switch existed, it was extended to 123 rows and 7 diagnostic prefixes; the 106 rows and 6 prefixes of item 30 are unchanged in it. On the same day, after the owner approved DECISIONS item 38 and before any code of the finer comparison was in the source tree, it was extended to 134 rows and 9 prefixes; the 123 rows and 7 prefixes are unchanged in it. The code that this chapter describes was written after the rows it serves. The first formal run of the group `solar`, on 21 December 2026, has 103 PASS and 3 FAIL of 106 rows, so its receipt reads FAIL: three comparisons of §16 between meshes exceed their gates, and the shock front of the two-dimensional solver shows a column-to-column (odd–even) instability with the HLLD pair that grows in time and faster on a finer mesh. The owner approved a switch to two-wave fluxes at the faces of strong-shock cells as its cure on 22 December 2026 (DECISIONS item 35). The formal run of 22 December 2026 was made with the switch. It has 120 PASS and 3 FAIL of 123 rows, so its receipt reads FAIL as well: the seventeen rows of the switch pass, and the same three comparisons of §16 exceed their gates again, on the flank of the front. The formal run of 22 to 23 December 2026 was made with the eleven rows of item 38. It has 129 PASS and 5 FAIL of 134 rows, so its receipt reads FAIL as well: nine of the eleven pass, `cap.finer.normal_speed` and `cap.finer.compression` exceed their gates on the flank of the front, and the three comparisons of §16 that failed before fail again. The group `solar` holds a test program for each of the 134 rows; its last three tests make the timing pilot, make the cap campaign of item 30 and score it. Since 24 December 2026 the inventory also names the 25 rows of the second reading of the front (DECISIONS items 40 to 42), which no formal run has judged; each is written by a registered test ([Section 12.12](#1212-verification-the-group-solar)). The switch stays off unless a deck or a caller states it ([Section 12.3.1](#1231-the-shock-front-switch)). Until the campaign has been run and scored, the rows that need it (36 in the run of record, 47 with the eleven of the second reading) cannot pass, and neither can the receipt of the group; while the stop rule or the budget rule holds the campaign back, those rows are SKIP ([Section 12.12](#1212-verification-the-group-solar)). The formal script is `tests/run_stage_b.sh`. `STATUS.md` holds the rows of the formal run, the analysis of its failures and every development result; this chapter reports none. Do not use any of it for science.

What stage B covers (item 30, "Scope of stage B"):

- the verification wind of proposal §8 and the static control of B3 item 1, each with an optional small pressure pulse;
- the minimal quiet-state interface of design A (N11, phase DP1a): a quiet reference subtracted at the faces, gravity counted once through the stored energy, two conservation ledgers and an independent audit of the boundary transfers;
- the driven cap of §9.4, run from the deck `solar-cap-1`, and the matched radial columns of §2;
- shock and contact tracking (§13) and the numerical part of §16;
- the series archive `amhd-series-1` written from the solver, with its two surface tables (§14, Appendix C2).

What stage B does not cover (item 30, "Not in stage B"; item 20, term 6): rotation and the aligned rotating wind; a lower corona, heat conduction and radiative loss; design A beyond phase DP1a; any parallel execution as evidence (runs on several processes exist since step MP3 as development runs, [Section 11.11.11](#111111-several-processes)); the SEP reader and particles; any use of event data. The code is serial, runs offline and is not linked into AMPS. The wind and the cap are verification inputs chosen to admit a known solution; they are not a model of an event (`amps_mhd/problems/solar.hpp`). All of it is built only with `AMHD_SOLAR=1`, the default, except the generic parts named in [Section 12.13](#1213-files-and-targets-added-by-stage-b).

**Where the authority lies.**

- DECISIONS item 20 grants part 2 in two stages on seven terms. Those that bind stage B: a reference is built and checked before the solver it judges (term 2); gates and expected rows are frozen before any two-dimensional solver output (term 4); every run manifest records whether the initial data contain a shock jump, with the limitation label, and `shock-layer` stays off (term 5); every exclusion stands (term 6); the 200-step timing pilot precedes the cap campaign (term 7).
- Item 30 fixes the gates, the definitions, the references R1 to R4, the 106 rows and the 6 diagnostic prefixes, the pre-run contract of the quiet-state interface, the timing pilot, the run matrix and the rule to stop and report before the campaign.
- Item 31, readings a to z, records how the implementer reads each place that item 30 leaves open, each before the output it concerns. Every reading is open to the owner; a different reading by the owner means the rows concerned are run again. Reading w has three amendments and reading y two additions.
- Item 32 is the owner's decision to judge three rows by a different measure. No gate changed.
- Item 34 is the owner's decision of 22 December 2026 on the first formal run: the HLLD pair receives a cure of the odd–even instability of the shock front, designed and approved before any code; the three failing rows stay FAIL, and no gate or definition changes.
- Item 35, approved by the owner on 22 December 2026, is the design of that cure, the shock-front switch: the sensor, the face rule, seventeen added rows with their gates and three definitions, the diagnostic prefix `cap.switch.`, two control cases of the campaign and the seven departures that its approval accepts (among them the solver of record, the deck schema, the inventory, the run matrix and the archive flags). Item 31, readings aa and ab, record what the code of the switch needs beyond item 35 and the fixtures of the fifteen rows `switch.*`, each before the code or the output it concerns; reading ac records how the dry run of item 35 is made and judged.
- Item 36 is the owner's decision of 22 December 2026 on how two rows of the switch are judged. No gate changed.
- Item 37 is the owner's decision of 22 December 2026 on the formal run with the switch: the base comparison must contain samples inside the cap, by a finer pair of meshes whose design is approved before any code and any output, and the three failing rows stay FAIL and open until that comparison is in.
- Item 38, approved by the owner on 22 December 2026, is the design of that comparison: one case on 2,048×512, compared with 1,024×256 by the rules of the base comparison, with eleven rows `cap.finer.*` and two diagnostic prefixes. Item 31, reading ad, records what its code needs beyond item 38, before that code was compiled or run.

A change of any number, row or fixture of item 30, or of any number, row or definition of item 35, needs a versioned decision. A failed row is reported as FAIL; no gate is changed because of a result.

### 12.2 The physical setup

**Frame, units and mesh.** SI units throughout; angles in radians; times in seconds since the start of the run. The frame is inertial and does not rotate; its origin is the point mass and its polar axis is the axis of symmetry. Components are along (r, θ, φ), as in [Section 11.2](#112-the-discrete-model). The meshes of item 30 (definition 1) cover the northern hemisphere, 0 ≤ θ ≤ π/2, from 2.5 to 50 R☉ with logarithmic radial faces and uniform angular faces: 256×64, 512×128 and 1,024×256 cells (nr × nθ). The face-phase mesh is 769×193. The extended mesh keeps every interior radial face and appends whole cells of the same ratio until the outer radius is at least 60 R☉.

**Constants of the wind** (`Solar::WindParameters`, the values of the card of proposal B1):

| Symbol | Member | Value | Meaning |
|---|---|---|---|
| R☉ | `kSolarRadius_m` | 6.957e8 m | solar radius |
| GM | `gm_m3_s2` | 1.3271244e20 m³ s⁻² | gravitational parameter of the point mass (`kSolarGM_m3_s2`) |
| r0 | `r0_m` | 2.5 R☉ = 1739250000 m | base radius, the inner radius of every mesh |
| ρ0 | `rho0_kg_m3` | 1e-14 kg m⁻³ | base density |
| u0 | `u0_m_s` | 6e5 m s⁻¹ | wind speed |
| v_A0 | `alfven0_m_s` | 2e5 m s⁻¹ | base Alfvén speed |
| γ | `gamma` | 1.6666666666666667 | ratio of specific heats |
| μ0 | `mu0` | `kMu0` | vacuum permeability [H m⁻¹] |

**The verification wind** (pack `wind`, proposal §8). With x = r/r0:

```text
v_r = u0        ρ = ρ0 x⁻²        B_r = B0 x⁻²        p = p0 x⁻³        (every transverse component zero)
p0 = ρ0 GM / (3 r0)               B0 = √(μ0 ρ0) v_A0
Q(r) = Q0 x⁻⁴                     Q0 = (2γ − 3)/(γ − 1) · u0 p0 / r0
Ψ(θ) = 2π r0² B0 (1 − cos θ)
```

p0 [Pa] is the base pressure, B0 [T] the base field, Q [W m⁻³] the prescribed heating per volume and Ψ [Wb] the flux function, the open flux between the axis and the cone of colatitude θ. The radial mass flux ρ u r² and the radial magnetic flux r² B_r are constant, and dp/dr = −ρ GM/r². The wind runs under point-mass gravity with this heating.

**The static control** (B3 item 1, item 30 definition 5), with the same base values, at rest and without heating, with no field or with the radial field of the wind:

```text
ρ = ρ0 exp[3 (r0/r − 1)]        p = c_T² ρ        c_T² = p0/ρ0 = GM/(3 r0)
```

**The pressure pulse** (item 30, definition 4). Either equilibrium may carry it, at unchanged density and velocity and independent of θ:

```text
δp = ε p_q(r) cos⁴[π (r − r_c) / (2w)]   inside |r − r_c| < w,   δp = 0 outside
```

p_q is the pressure of the equilibrium it is added to. Item 30 fixes ε = 1e-3 and w = 5 R☉, with r_c = 10 R☉ in the wind and 20 R☉ in the static control. The pulse is a fixture of the tests: `Solar::PulseParameters` defaults to ε = 0, and the deck `solar-cap-1` carries no pulse. The quiet state of either pack never contains the pulse.

**The driven cap** (pack `cap`, proposal §9.4). A finite-duration inflow of tagged material through the fixed inner radius of the wind:

```text
S(y) = sin²(π y)   for 0 < y < 1,   S = 0 otherwise
W(θ) = 1                                              θ ≤ θ_core
     = cos²[π (θ − θ_core) / (2 (θ_edge − θ_core))]   θ_core < θ < θ_edge
     = 0                                              θ ≥ θ_edge
g = W(θ) S(t/T)
at r = r0:   v_r = u0 + Δu g     ρ = ρ0 (1 + G g)     p = p0 (1 + G g)     B_r = B0
```

The transverse components are zero. The drive is `none`, `uniform` (W = 1 at every angle) or `localized` (the window above). The driver constants of the card (`Solar::DriverParameters`):

| Symbol | Member | Value |
|---|---|---|
| T | `duration_s` | 3600 s |
| Δu | `delta_u_m_s` | 1.4e6 m s⁻¹ |
| G | `gain` | 2: at full drive density and pressure reach 1 + G times their wind values |
| θ_core | `core_angle_rad` | 0.4363323129985824 rad (25°) |
| θ_edge | `edge_angle_rad` | 0.7853981633974483 rad (45°) |

The passive tag marks the injected parcel: its fraction is 1 wherever g > 0 and 0 elsewhere. For a zero drive the tag is switched off (§9.4: "For zero drive explicitly disable the tracer"). Field-parallel inflow has no tangential electric field, so the voltage of the inner boundary is zero.

**The driver on a boundary face** (item 31, readings e, f and g):

- The state of a face of the inner boundary is the state above at g = W̄ S(t/T), where W̄ is the exact solid-angle mean of the window over the face, ∫W sin θ dθ / (cos θ_lo − cos θ_hi) (`WindowFaceMean`). The face flux is the physical flux of that state.
- The tag of a face, while 0 < t < T, is the solid-angle fraction of the face on which the window is positive (`WindowFaceSupport`). On the three main meshes 45° is a cell face, so the fraction is exactly 0 or 1; on 769×193 one face straddles 45°.
- The two ghost cells below the base hold the driven state continued along the wind profile, with g taken at the ghost point. They only bound the limited slope of the first cell; the boundary flux is the flux of the face state.

**The quiet state** is the undriven wind without the pulse (pack `wind`) or the static profile without the pulse (static control). Its reference mass flux is the steady mass flux of the wind face, 2π ρ0 u0 r0² (cos θ_lo − cos θ_hi) through a radial face and zero through a conical face, and zero everywhere for the static control. Both have zero discrete divergence.

**Boundaries.** The wind and the cap are meant for `inflow` at the base and `outflow` at the outer radius; the static control is meant for the analytic `exterior` at both radii (definition 5). In the deck `solar-cap-1` the polar axis is `axis` and the equator is `reflect` ([Section 12.3](#123-what-the-solver-does-differently-in-stage-b)).

### 12.3 What the solver does differently in stage B

The stage B additions live in the same `MeridianSolver` as stage A ([Section 11.5](#115-amps_mhdmeridian_solverhpp-the-update)). With every new option at its default, the stage A operator is unchanged. The header comment of `amps_mhd/meridian_solver.hpp`, "Stage B additions", is the contract.

**Gravity and the stored energy** (item 30, pre-run contract; `MeridianOptions::gm_m3_s2` > 0, spherical mesh only). The point mass at the origin has the potential Φ = −GM/r [J kg⁻¹]. The stored energy is then the combined energy, gas, kinetic, magnetic and potential:

```text
stored energy of cell i:      ℰ_i = E_i + M_i Φ_i        Φ_i: exact volume mean of Φ over the cell
energy flux through face f:   F_E,f + Φ_f F_M,f           Φ_f: exact area mean of Φ over the face
recovery of the fluid energy: E_i = ℰ_i − M_i Φ_i
radial momentum source:       −M_i ⟨GM/r²⟩_i
```

E is the energy of section 11.2, M_i the mass of the cell [kg] and F_M,f the mass flux of the face [kg s⁻¹]. No gravitational work is applied as a source: gravity enters the energy once, through the potential flux of the faces. The same potential moments serve initialization, recovery, the face flux and restart; `cell_potential_J_kg`, `radial_face_potential_J_kg` and `conical_face_potential_J_kg` return them. Without gravity (`gm_m3_s2` = 0) the stored energy is E, as in stage A. No energy correction exists.

The work form of the energy update is an identity of the scheme that a test evaluates independently (`MeridianStepFluxes`; design A, N11). With every flux of the last accepted step taken outward through the faces f of cell i,

```text
change of (ℰ_i − M_i Φ_i) = − Σ_f fluid_energy_f − Σ_f (mass_f − reference_mass_f)(Φ_f − Φ_i) + heating_i
```

which holds because the reference mass flux has zero divergence.

**Heating** (`MeridianOptions::heating`). The problem supplies the integral of a prescribed heating rate over each cell (`MeridianProblem::HeatingW`, [W]), which is added to the energy rate. The rate does not depend on the state.

**The quiet reference and the subtraction at the faces** (`subtract_equilibrium`; design A, N11). The problem supplies a quiet state apart from the initial state (`QuietState`, `QuietPsiWb`, `QuietBoundaryVoltageV`; by default the initial state). Its operator is evaluated once, at the start time.

- The rate of every conserved quantity is formed from face differences of (live flux) − (quiet counterpart). For mass and tags a reference mass flux is added, which the problem supplies (`ReferenceMassFluxKgS`) and which must have exactly zero discrete divergence in every cell; the solver checks this bit for bit and refuses the run otherwise.
- Sources enter as S(U) − S(U_quiet). The heating is the same in both and drops out.
- The tag flux of a face is the fraction of the donor cell, chosen by the sign of the effective mass flux, times the effective mass flux. Tags are never subtracted. A problem without a reference mass flux cannot carry tags in this mode; that run is refused.
- Where a live face uses the two-wave substitute of the face solver, its quiet counterpart is the two-wave flux of the quiet state, and the edges it touches use the two-wave voltage of the quiet state.
- This replaces the cell-by-cell subtraction of a stored rate that the solver used until 20 December 2026; the two are never combined.

**Boundaries added by stage B** (`MeridianBoundary`, beside those of [Section 11.2](#112-the-discrete-model)):

| Value | Meaning |
|---|---|
| `inflow` | Radial boundaries. Prescribed inflow faster than the fast speed: the face flux is the physical flux of the state that the problem prescribes for the face (`MeridianProblem::InflowState`), the boundary-edge voltages are the problem's, and the ghost cells come from the problem's state. A prescribed state that is not faster than the fast speed along the normal is refused with `Code::unsupported`, at creation and at every stage |
| `outflow` | Radial boundaries. Outgoing flow faster than the fast speed: the face flux is the physical flux of the interior face state, and the ghost cells are a zero-gradient continuation. If a characteristic enters through a face of the boundary, the attempt is refused with `Code::missing_coverage` and the accepted state is kept: no external data exist for it. A smaller step is not tried |
| `reflect` | Angular boundaries off the axis (the equatorial plane). Mirror symmetry with v_θ and B_θ odd and every other component even. The face carries the normal momentum flux of the mirror Riemann problem and nothing else, and its edges carry exactly zero voltage. The normal magnetic flux through the boundary faces must be exactly zero |

**Matched columns and lockstep** (proposal §2). With `transport = MeridianTransport::columns` the same operator runs with every exchange across conical faces, the polar and azimuthal velocity and field, the induction and the whole polar momentum equation suppressed. The radial curvature force with the transverse diagonal stresses is kept. `MeridianSolver::StepLockstep` advances several solver objects together: every arm plans its own bound, all try the smallest, and if any arm rejects the attempt all arms discard it and retry with half the step (each arm counts the rejection). The arms differ then by the lateral coupling alone and not by their step sequences.

**Smaller changes of the operator**, each recorded in item 31:

- *Polar geometric source* (reading k; `polar_source_at_face_centroid`). When set, the stresses of the polar source (T_φφ cot θ − T_rθ)/r are taken at the radius of the centroid of the cell's conical faces, from the cell value and its limited radial slope, instead of at the volume centroid. For data that do not depend on θ the source then cancels the difference of the two conical-face momentum fluxes to rounding, which the null of the matched columns needs. The default is off; the solar runs switch it on.
- *Tag fraction on a conical face* (reading o). The value of a quantity on a conical face is its cell value plus the θ slope times the angular offset plus the radial slope times the offset between the centroids of the face and of the cell. For the tag fraction the radial term is left out, so that the face value lies between the fractions of the two cells that share the face. Other quantities keep the offset.
- *Initial quadrature* (reading i; `quadrature_points`). 3 or 5 Gauss points per direction for the cell integrals of the initial and of the quiet state. The solar runs use 5; the stage A packs keep 3.
- *Radial breakpoints* (reading q; `MeridianProblem::RadialBreakpoints`). A problem may name radii at which its data or a derivative is not smooth; the initial quadrature of a cell is then applied separately on each side. The solar packs name the two ends of the pulse.

**The fixed 35° sector** (proposal §16; item 31, reading b). With `sector_cells` > 0 the solver keeps a second effective ledger over the first `sector_cells` angular cells, counted from θ_min. For a cap deck that number is `Solar::CapSectorCells`: the whole cells whose angular midpoints lie below 35°. The upper boundary of the sector is then a cell face: 35.16° on 256×64, 512×128 and 1,024×256, and 34.97° on 769×193. The sector ledger is bookkeeping and does not enter the update.

**The two ledgers** (design A, N11; item 30, "Two ledgers"). Each line keeps the stage A fields of [Section 11.5](#115-amps_mhdmeridian_solverhpp-the-update) and the identity current = initial + boundary + source + equilibrium.

| Term | Effective ledger, `Ledger()` | Raw ledger, `RawLedger()` |
|---|---|---|
| `boundary` | the effective boundary flux: live minus quiet counterpart, plus the reference mass flux for mass; the donor fraction times the effective mass flux for a tag | the flux of the live state alone |
| `source` | the applied sources (geometric, gravity, heating) | the sources of the live state alone, the heating included |
| `equilibrium` | zero by construction; a nonzero value is an error | the correction term: the time integral of (applied rate − unsubtracted rate), summed over the cells |

Both must recover the same inventory. Without subtraction they coincide. A tag has only the effective form; its raw line repeats the effective one. With gravity the energy line is the stored energy, and the boundary energy flux includes the potential flux. `SectorLedger()` is the effective ledger of the fixed sector; its boundary term includes the conical face that closes the sector. `BoundaryTotals()` gives the time-integrated inflow per side, effective and raw, and `heating_J`, the time integral of the prescribed heating over the domain, booked whether or not it is applied (it drops out of the subtracted mode).

**The boundary audit** (`audit_boundary`; `amps_mhd/meridian_audit.hpp`; item 31, reading h). It compares, entry by entry, every transfer that the cell update consumed from a boundary face with the same transfer rebuilt by separate code; an entry is one quantity through one boundary face at one stage of one accepted step. The boundary faces are enumerated from the mesh, so a face missing from both the update and the ledger is still expected. How independent the rebuilt transfer is depends on the boundary kind (reading h):

- `inflow` and `outflow`: flux formulas written a second time in `src/meridian_audit.cpp`, on the problem's prescribed state requested again or on the interior face state formed again;
- `axis`, and every quantity of a mirror wall except the normal momentum: expected exactly zero;
- the normal momentum of a mirror wall, and the kinds `exterior`, `copy` and `periodic`: the face states are assembled again, but the face kernel is shared with the solver.

The audit does not change the update. `AuditReport()` returns its sums.

**Restart.** `MeridianRestart` adds the stage B identity: GM, the stored-energy convention (0 the fluid energy, 1 the combined energy), heating, transport, quadrature points, sector cells, audit, the polar-source option, the identity of the quiet state (`QuietName()`), the cell potential moments and the totals of the quiet state. A record made with another convention, another potential or another quiet state is refused with `Code::generation_conflict`. The quiet operator is not stored; it is rebuilt from the problem's data at the start time. Since item 35 the identity also holds the shock-front switch and its threshold, compared bit for bit; a record of another switch or another threshold is refused with `Code::generation_conflict` ([Section 12.3.1](#1231-the-shock-front-switch)). The byte layout has two forms ([Section 11.6](#116-amps_mhdmeridian_restarthpp-restart)). A run without the switch writes the magic `AMHDRST3`, and its records are byte for byte those written before the switch existed. A run with the switch writes the magic `AMHDRST4`: the same fields followed by the switch block (the switch, its threshold and the counters `shock_cells` and `shock_faces`). The reader accepts both and refuses an `AMHDRST4` record whose switch block is all zero. Records with `AMHDRST1` and with the stage A layout `AMHDRST2` are refused as a wrong magic.

**Fault controls of stage B** (`MeridianFault`; tests only, never a qualification result): `quiet_from_perturbed`, `gravity_twice`, `mass_correction_twice`, `donor_by_numerical_flux`, `boundary_face_omitted`, `equator_parity`, `column_polar_source`. Each defect is described beside its value in the header.

#### 12.3.1 The shock-front switch

**Status.** EXPERIMENTAL, like the rest of this chapter. The switch was designed in DECISIONS item 35, which the owner approved on 22 December 2026 before any code of it existed; item 31, readings aa and ab, record what the code needed beyond the design and the fixtures of its rows. **The switch stays off unless a deck or a caller states it:** `MeridianOptions::shock_switch` defaults to `none`, and a deck `solar-cap-1` without its two keys runs without it ([Section 12.9.3](#1293-deck-keys-of-solar-cap-1)). With `none` the update is the one without this option, bit for bit. Its seventeen rows have formal results since 22 December 2026; `STATUS.md` holds them.

**Why** (items 34 and 35). In the first formal run of stage B, on 21 December 2026, the shock front of the driven cap alternates from column to column with the HLLD pair: the odd–even (carbuncle) instability of a strong shock that lies along the mesh, with a face solver that resolves the contact and the Alfvén waves exactly (Quirk 1994, Int. J. Numer. Methods Fluids 18, 555). Item 35 records the mechanism its author read from the archives of that run: the pattern is made in the rows of the steep pressure rise of the front and carried away behind it, and the two-wave and first-order controls of that run do not alternate. The switch is meant for this instability. It gives the flux of the registered two-wave solver `hll` to the faces of the cells of a strong shock and keeps the configured face solver at every other face. It selects between two registered face solvers and changes no flux formula; the flux correction `shock-layer` of part 1 stays off and is not extended to two dimensions. Item 35 also records the risk of the design: the paper that defines the sensor pairs the two-wave flux with the MinMod limiter and presents the pair as a safeguard against unphysical states, not as a cure of this instability; a dry run of three cases precedes the formal rerun to test whether the flux alone is enough.

**The sensor `pressure-jump-1`** (`MarkShockCells` in `src/meridian_solver.cpp`). It is the criterion of Mignone et al. (2012, ApJS 198, 7, Appendix B, eq. B1). With i the radial and j the angular index of a cell, a cell (i, j) is marked when both strict inequalities hold:

```text
σ(i, j) = |p(i+1, j) − p(i−1, j)| / min(p(i+1, j), p(i−1, j))
        + |p(i, j+1) − p(i, j−1)| / min(p(i, j+1), p(i, j−1))                 σ(i, j) > ε

div v(i, j) = [ A_r(i+1, j) w_r(i+1, j) − A_r(i, j) w_r(i, j)
              + A_θ(i, j+1) w_θ(i, j+1) − A_θ(i, j) w_θ(i, j) ] / V(i, j)       div v(i, j) < 0

w_r(i, j) = [v_r(i−1, j) + v_r(i, j)] / 2         w_θ(i, j) = [v_θ(i, j−1) + v_θ(i, j)] / 2
```

- p [Pa] is the gas pressure and v_r, v_θ [m s⁻¹] the velocity components of the recovered cell primitives of the evaluation. A neighbour beyond a boundary is the ghost cell of that evaluation, the one the reconstruction uses. Recovery and the ghost cells refuse a pressure that is not positive, so both denominators are positive and σ is finite.
- σ is dimensionless. The differences are those of the two neighbours, not halved: item 35 reads the paper's "standard central difference operator" so.
- A_r(i, j) [m²] is the area of the radial face between the cells (i−1, j) and (i, j), A_θ(i, j) [m²] that of the conical face between (i, j−1) and (i, j), and V(i, j) [m³] the cell volume. w_r and w_θ are the face-normal velocities on these faces, each the mean of the two cells that share the face. div v is in s⁻¹. It is formed with the operations of the archive array `div_v` in the same order, with the ghost cell where that formula takes the cell's own value on a boundary face.
- ε is `MeridianOptions::shock_switch_threshold` (dimensionless). The library has no default: a caller that turns the switch on states it. The campaign uses ε = 5, the default of the paper.
- *Column mode* (`transport = columns`). The second term of σ and the two conical faces of div v are left out: σ(i, j) = |p(i+1, j) − p(i−1, j)| / min(p(i+1, j), p(i−1, j)) and div v(i, j) = [A_r(i+1, j) w_r(i+1, j) − A_r(i, j) w_r(i, j)] / V(i, j). Item 35 chose this form so that data that do not depend on θ mark the same cells in both modes.
- *No memory.* The sensor is evaluated in every evaluation of the live state: at creation, in the first stage of every step and in the second stage of every attempt, in `SampleOperator()` and in the check of a restored state in `Restore`. Nothing is kept between evaluations, so a rejected attempt leaves no mark and a restart does not depend on the marks.
- *The quiet pass is never switched.* In the equilibrium-preserving mode the operator of the quiet state is evaluated once without the sensor; beside its own fluxes and voltages it stores the two-wave flux of every face and the two-wave voltage of every edge, which a switched live face or a rebuilt live edge subtracts (below).
- *Test hook.* With `shock_switch_test_cells` the listed cells are marked in place of the sensor's result, and the sensor is not evaluated ([Section 12.4](#124-additions-to-amps_mhdmeridian_solverhpp)).

**The face rule.** A face takes the flux of the two-wave solver `hll` in place of the configured face solver when at least one of the two cells it separates is marked. The paper says that a flagged zone is "updated with the HLL Riemann solver" and gives no rule for a single face; this rule is the choice of item 35. At a boundary:

- a face of an `exterior` or `copy` boundary follows its one interior cell (a ghost cell is never marked);
- a face of a `periodic` boundary follows its two cells, the cell beyond being the image of a cell of the mesh;
- never switched: a collapsed face on the axis; a face of an `inflow` or `outflow` boundary, which poses no Riemann problem; a face of a `reflect` boundary, whose two sides are mirror images, so that no alternation crosses it; and in column mode every conical face, which carries no flux.

Not taken from the paper: the MinMod limiter in the neighbours of a flagged zone. Item 35 keeps the reconstruction unchanged, because the owner's decision names the flux and the paper says that the two measures "may be selected and combined independently".

**What follows a switched face.** The paths are those that serve a fallback of the face solver since stage B.

- *Edge voltages* (rule A4). Every edge that touches a switched face is rebuilt as a two-wave stencil: the two-wave weights and dissipation speeds of its four faces and transverse velocities upwinded with those weights. It is counted in `compatible_hll_edges`. Edges whose voltage is fixed are not rebuilt: on the axis, on a mirror wall, every edge in column mode, and an edge whose voltage the problem prescribes. Beyond a boundary the stencil reads the ghost faces that the stage A rules form there; they carry the mark of the face they copy, mirror or repeat periodically, and no mark where the problem supplies the data (`exterior`, `inflow`). *An edge that touches no switched face keeps its own stencil, but at second order it is not untouched by a switched face nearby:* the stencil of an edge takes limited slopes of the upwind transverse velocity over three faces of each of its two fans, so it reads eight faces, the four that touch the edge and the next face outward on each side. The velocity stored on a face carries the weights of the solver that served the face, and at a switched face that is the two-wave solver. Such an edge therefore differs in its slopes from the same edge of a run without the switch (by 3.5e-8 V at most where the largest voltage is 1.6e-3 V, in the fixture of `switch.edge.two_wave`). This is how rule A4 has always treated the neighbours of a fallback face. At first order there are no slopes and the edge reads only the four faces that touch it.
- *Subtracted mode* (`subtract_equilibrium`). A switched face subtracts the two-wave flux of the quiet state, in all five fluid fluxes and in the toroidal induction flux, in place of the quiet flux of the configured solver; the reference mass flux is added as at every face. A rebuilt edge subtracts the two-wave voltage of the quiet state.
- *Time step.* Unchanged: the step bound takes the largest signal speed that the face reports, and the two solvers report the same outer speeds.
- *Reports.* A switched face reports what the two-wave solver reports: its branch, its fallback reason and whether it used a documented analytic limit. It is counted in `face_solves`, like every Riemann problem, and in `shock_faces`. **The switch is not a fallback of the face solver:** `face_fallbacks`, the fallback arrays of `SampleOperator()` and flag bit 4 of the archive record only what the solver in use at a face reports, never the switch itself.
- *Counters and samples.* `MeridianCounters::shock_cells` and `shock_faces` are the marked cells and the switched faces summed over the two stage evaluations of every accepted step, as `face_fallbacks` is; a rejected attempt adds nothing. `SampleOperator()` returns the marks of its own evaluation: `shock_cell` per cell, `radial_switched` and `conical_switched` per face. Without the switch all of them are zero.
- *Archive.* Flag bit 5 of the record `flags` marks the cells with a switched face in the operator sample of the accepted state at the output time ([Section 12.10](#1210-the-series-archive-of-a-cap-run)).

**Refusals.** `Create` (and so `Restore`) refuses a threshold that is not finite or not positive, the face solver `hll` and some boundary audits with the switch, and a threshold or a test list without it; the codes are listed in [Section 12.4](#124-additions-to-amps_mhdmeridian_solverhpp). The deck refusals are in [Section 12.9.3](#1293-deck-keys-of-solar-cap-1).

### 12.4 Additions to `amps_mhd/meridian_solver.hpp`

**Problem interface.** New virtual members of `MeridianProblem`, each with a default, so that a stage A pack needs no change:

```cpp
// The quiet reference (defaults: the initial state, its flux function, its voltage, Name()).
virtual Result<MeridianState> QuietState(const MeridianPoint& at) const;
virtual Result<double> QuietPsiWb(const MeridianPoint& at) const;
virtual Result<double> QuietBoundaryVoltageV(const MeridianPoint& at) const;
virtual std::string QuietName() const;
// Reference mass flux [kg/s] toward +r (radial face) or +theta (conical face); default: none.
virtual bool HasReferenceMassFlux() const;                                      // default false
virtual Result<double> ReferenceMassFluxKgS(const MeridianFaceBox& face) const; // default 0
// Boundary and source data.
virtual Result<MeridianState> InflowState(const MeridianBoundaryFace& face) const;  // default: point state at the face centroid
virtual Result<double> HeatingW(const MeridianCellBox& cell) const;             // integral over the cell [W]; default 0
virtual std::vector<double> RadialBreakpoints() const;                          // default: none
```

`MeridianBoundaryFace` carries `time_s`, `inner` (true on r_min, false on r_max), `x1` (r of the face), `x2_lo`, `x2_hi`, `x2_centroid` (θ range and area centroid) and `quiet` (true when the unforced data of the quiet state are requested). `MeridianCellBox` is a cell as the box `x1_lo`..`x1_hi`, `x2_lo`..`x2_hi`; `MeridianFaceBox` is a face as a degenerate box with the flag `radial`. A quiet state does not depend on time: `at.time_s` is the start time.

**Options** (`MeridianOptions`, stage B fields):

| Field | Default | Meaning |
|---|---|---|
| `gm_m3_s2` | 0 | GM of a point mass at the origin [m³ s⁻²]; 0 disables gravity and keeps the stage A energy variable. Spherical mesh only |
| `heating` | false | Add the problem's `HeatingW` to the energy rate |
| `transport` | `full` | `full` or `columns` (`MeridianTransportName` gives the token) |
| `quadrature_points` | 3 | Gauss points per direction for the initial and the quiet cell integrals: 3 or 5 |
| `sector_cells` | 0 | Leading angular cells of the sector ledger; 0: none |
| `audit_boundary` | false | Run the boundary audit; does not change the update |
| `record_step_fluxes` | false | Keep the face transfers of the last accepted step (`LastStepFluxes`); does not change the update |
| `polar_source_at_face_centroid` | false | Where the polar geometric source is evaluated (reading k) |
| `force_two_wave_radial_face` | −1 | **Tests only.** Forces the two-wave flux on one radial face |
| `shock_switch` | `none` | The shock-front switch of [Section 12.3.1](#1231-the-shock-front-switch): `MeridianShockSwitch::none` or `pressure_jump_1`. `MeridianShockSwitchName` gives the deck token, `none` or `pressure-jump-1` |
| `shock_switch_threshold` | 0 | The threshold ε of the sensor, dimensionless. With `pressure_jump_1` it must be finite and positive; with `none` it must be 0. The library has no default threshold: a caller that turns the switch on states it |
| `shock_switch_test_cells` | null | **Tests only.** A shared list of cell indices (`MeridianMesh::cell`) that are marked in place of the sensor's result, so that tests can exercise the face rule, the edge rule and the quiet counterpart on chosen cells. Null in every production use. It needs `pressure_jump_1`, whose threshold must still be valid and is then not used. Like `stage_fault`, it is not part of the restart identity |

`subtract_equilibrium` keeps its name; its meaning is the face subtraction above.

**Refusals of the shock-front switch** (DECISIONS item 31, reading aa). `Create`, and so `Restore`, refuses:

| Option | Refused | Code |
|---|---|---|
| `shock_switch = pressure_jump_1` | a threshold that is not finite or not positive | `invalid_input` |
| `shock_switch = pressure_jump_1` | the face solver `hll`: there is nothing to switch to | `invalid_input` |
| `shock_switch = pressure_jump_1` | `audit_boundary` on a mesh that has an `exterior`, `copy` or `periodic` boundary on any side, because the audit does not rebuild a boundary face that the switch may change. The boundaries of the cap (`inflow`, `outflow`, `axis`, `reflect`) are accepted | `unsupported` |
| `shock_switch = pressure_jump_1` | a test list that names an index that is not a cell of the mesh (the index is reported) | `invalid_input` |
| `shock_switch = none` | a threshold other than 0 (a NaN included) | `invalid_input` |
| `shock_switch = none` | a test list | `invalid_input` |
| any other value of `shock_switch` | always | `invalid_input` |

**Counters.** `MeridianCounters` gains `shock_cells` and `shock_faces`: the cells the sensor marked and the faces that took the two-wave flux for that reason, summed over the two stage evaluations of every accepted step, as `face_fallbacks` is. Both stay zero without the switch. A switched face is counted in `face_solves` and `shock_faces`; the switch itself is never counted in `face_fallbacks`.

**Restart fields.** `MeridianRestart` gains `shock_switch` (the `MeridianShockSwitch` as an integer) and `shock_switch_threshold`, both zero without the switch. `Restore` compares them with the options, the threshold bit for bit, and refuses a difference with `Code::generation_conflict`. The two counters travel with the other counters. The test list is not part of the identity. Which byte layout a record gets is described in [Section 11.6](#116-amps_mhdmeridian_restarthpp-restart).

**Solver** (`MeridianSolver`, new members):

| Member | Purpose |
|---|---|
| `static StepLockstep(arms, land_s)` | One step of several solver objects with the common smallest time step; all arms must stand at the same time; lands exactly on `land_s` when it is within reach. On an error no arm has advanced |
| `static AdvanceLockstep(arms, time_s)` | `AdvanceTo` for several arms in lockstep |
| `Ledger()`, `RawLedger()` | The effective and the raw ledger |
| `SectorLedger()` | The effective ledger of the fixed sector; `Code::unsupported` when no sector was requested |
| `BoundaryTotals()` | `MeridianBoundaryTotals`: per side (0 inner, 1 outer, 2 lower, 3 upper) and per ledger quantity, the effective and the raw time-integrated inflow, and `heating_J` |
| `quiet_solution()` | The quiet state as cell integrals and magnetic fluxes |
| `cell_potential_J_kg(i)`, `radial_face_potential_J_kg(i_face)`, `conical_face_potential_J_kg(i)` | Potential moments [J kg⁻¹] of the cells of radial index i, of a radial face and of the conical faces of radial index i; zero without gravity |
| `heating_W()` | The heating integral of every cell [W]; empty when heating is off |
| `LastStepFluxes()` | `MeridianStepFluxes` of the last accepted step; `Code::unsupported` when not recorded |
| `AuditReport()` | `MeridianAuditReport`: per quantity the summed mismatch, the summed expected transfers, the step aggregate, the summed operands, and the worst single entry with its location |

The ledger quantities are counted by `kMeridianLedgerQuantities` = 6 + 4: mass, radial and polar momentum, axial angular momentum, energy, toroidal flux, then the four tags.

`SampleOperator()` also returns, per face, the effective mass flux that the update applies (`radial_effective_mass`, `conical_effective_mass`) and the flux of every tag (`radial_tag_flux`, `conical_tag_flux`). Its energy flux per face excludes the potential part; the subtraction is not applied to its rates, voltages or the five face fluxes.

`OperatorSample` also holds the marks of the shock-front switch in its own evaluation: `shock_cell`, per cell (index `mesh.cell`), 1 where the cell is marked; `radial_switched` and `conical_switched`, per face (index `mesh.radial_face`, `mesh.conical_face`), 1 where the face took the two-wave flux because a cell it separates is marked. All are zero without the switch. A switched face has no entry in `radial_fallback` or `conical_fallback`, which report what the face solver itself did.

### 12.5 `amps_mhd/problems/solar.hpp`: the solar packs

Namespace `AMPS::MHD::Solar`; target `amhd_problems_solar`, include directory `problems/solar/include/`; built only with `AMHD_SOLAR=1`. Every class is pure analytic data.

| Name | Purpose |
|---|---|
| `kSolarRadius_m`, `kSolarGM_m3_s2` | R☉ = 6.957e8 m and GM☉ = 1.3271244e20 m³ s⁻² |
| `kSecondNormalHalfAngle_rad` | 2.109375° in radians: the half-angle of the second fit of the front's shape in the tracks of a cap run ([Section 12.8.2](#1282-amps_mhdanalysismeridian_trackerhpp-compression-layers-the-shock-front-and-the-material-boundary), DECISIONS item 40). `amhd-run` sets it for `solar-cap-1`; it is not a deck key |
| `WindParameters` | `r0_m`, `gm_m3_s2`, `rho0_kg_m3`, `u0_m_s`, `alfven0_m_s`, `gamma`, `mu0` (defaults in [Section 12.2](#122-the-physical-setup)); methods `p0_Pa()`, `B0_T()`, `sound0_m_s()` (√(γ p0/ρ0)), `heating0_W_m3()` (Q0) and `isothermal2_m2_s2()` (c_T²) |
| `PulseParameters` | `epsilon`, `centre_m` (r_c), `half_width_m` (w); `epsilon` = 0 means no pulse |
| `Drive`, `DriveName(d)` | `none`, `uniform`, `localized` |
| `DriverParameters` | `drive`, `duration_s`, `delta_u_m_s`, `gain`, `core_angle_rad`, `edge_angle_rad` |
| `Validate(w)`, `Validate(d)` | `Code::invalid_input` for non-finite or out-of-range parameters |
| `TimeProfile(d, t)` | S(t/T) |
| `Window(d, theta)` | W(θ) at a point: 1 for the uniform drive, 0 for none |
| `WindowFaceMean(d, theta_lo, theta_hi)` | Solid-angle mean of the window over a band |
| `WindowFaceSupport(d, theta_lo, theta_hi)` | Solid-angle fraction of a band on which the window is positive |
| `RadialProfile`, `WindAt(w, r)`, `HydrostaticAt(w, r, radial_field)` | Density, pressure and radial field of the wind or of the static control at a radius |
| `PulseAt(pulse, r)` | δp/p_q at a radius |
| `ProblemPtr` | `std::shared_ptr<const MeridianProblem>` |
| `WindSetup`, `MakeWind(setup)` | The wind with an optional pulse and an optional driver |
| `HydrostaticSetup`, `MakeHydrostatic(setup)` | The static control (`wind`, `pulse`, `radial_field`) |
| `AllowedProblems()`, `CheckAllowed(problem)` | The allowlist: `solar-cap-1` only; any other name is `Code::unsupported` |

**`MakeWind`** builds the wind from `WindSetup{wind, pulse, driver}`. It is meant for `inflow` at the inner and `outflow` at the outer radius, with `gm_m3_s2` = `wind.gm_m3_s2` and `heating` on. A driven wind injects tag 0, so the solver must be created with at least one tag. Its quiet state is the undriven wind without the pulse, with the reference mass flux of [Section 12.2](#122-the-physical-setup). Its `RadialBreakpoints` are the two ends of the pulse.

**`MakeHydrostatic`** builds the static control from `HydrostaticSetup{wind, pulse, radial_field}`; u0 and the heating of `wind` are not used. It is meant for `exterior` at both radii, with gravity and without heating. Its reference mass flux is zero.

`InitialDataContainJump()` is `false` for both. Failure behaviour: the factories return `Code::invalid_input` for non-finite or out-of-range parameters. A base inflow that is not faster than the fast speed is refused by the solver, not by the pack.

### 12.6 `amps_mhd/problems/solar_deck.hpp`: the deck `solar-cap-1`

Target `amhd_solar_deck` (built only with `AMHD_SOLAR=1`). The run program and the tests use this one piece of code, so the run that a deck describes is the run that the tests check.

| Name | Purpose |
|---|---|
| `kCapProblem` | `"solar-cap-1"` |
| `kCapInnerRadius_m`, `kCapOuterRadius_m` | 1739250000 m and 34785000000 m: 2.5 and 50 R☉ with the digits of the card |
| `kCapEquator_rad` | 1.5707963267948966 |
| `kCapCellCountTolerance` | 1e-9, relative: how close to a whole number the recovered cell count N must be |
| `kCapSectorAngle_rad` | 0.6108652381980153 (35°) |
| `kCapShockThresholdNotStated` | 0: the schema value of the key `shock_switch_threshold` that means "the deck does not state the key". It is not a threshold |
| `CapDeckSchema()` | The key schema of the card for the strict parser ([Section 4.8](#48-amps_mhdconfighpp-the-strict-configuration-parser-appendix-b1)), with the two optional keys of the shock-front switch beside the 40 of the card |
| `CapDeck` | A resolved deck: `nr`, `ntheta`, `base_nr` (cells to 50 R☉), `r_face_m`, `theta_face_rad`, `setup` (a `WindSetup` without pulse), `options` (complete `MeridianOptions`), `start_s`, `stop_s`, `output_stride_s`, `checkpoint_stride_s` |
| `ResolveCapDeck(parsed)` | A deck parsed with `CapDeckSchema()` resolved into mesh faces, problem setup and options |
| `MakeCapMesh(deck)` | `MeridianMesh::FromFaces` of the deck's faces |
| `MakeCapProblem(deck)` | `MakeWind` of the deck's setup |
| `CapSectorCells(deck)` | The leading angular cells whose midpoints lie below 35° (at least 1, at most `ntheta`); `ResolveCapDeck` leaves `sector_cells` at 0 |
| `CapOuterRadius(base_nr, appended)` | The `r_max_m` of a mesh with `base_nr` cells to 50 R☉ and `appended` whole cells beyond; `Code::invalid_input` unless `base_nr` ≥ 2 and `appended` ≥ 0 |

What `ResolveCapDeck` derives and the deck cannot choose:

- the boundary kinds `inflow` (base), `outflow` (outer radius), `axis` and `reflect` (equator);
- five Gauss points and the polar source at the conical-face centroid (readings i and k);
- one passive tag when the drive is on, none for `drive=none`;
- `subtract_equilibrium` on exactly when `balance=steady-wind-1`; gravity with the GM of the card; heating on; μ0 = `kMu0`;
- the angular faces of the uniform division of 0 to π/2, made as `MeridianMesh::Create` makes them.

**The shock-front switch** (DECISIONS item 35, departure 3; item 31, reading aa). Appendix B1 says "Implement the listed keys exactly"; item 35 keeps the card and adds two optional keys beside its 40, `shock_switch` and `shock_switch_threshold` ([Section 12.9.3](#1293-deck-keys-of-solar-cap-1)). A deck without them is the card as printed and runs without the switch, so the decks of the first formal run keep their meaning. The configuration layer has no optional key without a default, so the schema gives `shock_switch_threshold` the value `kCapShockThresholdNotStated`, and `ResolveCapDeck` asks the parsed deck whether a line stated the key. With `shock_switch=pressure-jump-1` it sets `options.shock_switch = MeridianShockSwitch::pressure_jump_1` and `options.shock_switch_threshold` to the stated value; with `none` both options keep their defaults, `none` and 0. Every case of the campaign states the key `shock_switch`, and the timing pilot and every case with the HLLD pair state the switch with the threshold 5 ([Section 12.12](#1212-verification-the-group-solar)), except the two control cases `noswitch-*`.

**The outer radius.** With N cells between 2.5 and 50 R☉ the ratio of neighbouring radial faces is 20^(1/N). A deck with `nr` = N + k and `r_max_m` = r_min 20^((N + k)/N) describes the same mesh with k whole cells of the same ratio appended. N is recovered as `nr` ln 20 / ln(`r_max_m`/`r_min_m`) and must be a whole number to 1e-9 (relative), at least 2 and at most `nr`; any other radius is refused. The first N + 1 radial faces are those of the unextended mesh bit for bit. The outer face of an extended mesh is the computed radius, which agrees with the deck's `r_max_m` to the tolerance and not necessarily to the last bit; the mesh's own faces are the authority.

Failure behaviour: every refusal is `Code::invalid_input` (`Code::unsupported` for a face solver that is not registered). Nothing is clamped or repaired.

### 12.7 `amps_mhd/meridian_series.hpp`: the series recorder

Namespace `AMPS::MHD`; target `amhd_meridian_series` (links the solver, the analysis library and the archive writer; it names no problem pack). One `MeridianSeriesRecorder` writes one series `amhd-series-1` from a running solver (Appendix C2, §14; item 30, choice f; item 31, reading w). Each `Append` turns the **accepted** state of the solver into one cut. The content of a cut is described in [Section 12.10](#1210-the-series-archive-of-a-cap-run).

| Name | Purpose |
|---|---|
| `kLedgerRevision`, `kSurfacesRevision`, `kLimitsRevision` | `amhd-ledger-1`, `amhd-surfaces-1`, `amhd-limits-1`: the first column of every row of the three tables |
| `kPotentialNone`, `kPotentialCellMean` | Tokens of the root key `potential`: `none` (no gravity) and `point-mass-cell-mean-1`, followed by `:` and GM in m³ s⁻² with 17 significant digits |
| `PotentialToken(options)` | The token for a solver with these options |
| `SeriesRunInfo` | What the caller knows and the solver does not (below) |
| `MeridianSeriesRecorder::Create(target_directory, solver, info)` | Starts the series. `target_directory` must not exist and its parent must. The mesh must be spherical, `info.tag_names` must name every tag of the solver, and a tracker with a fault fixture is refused. Nothing is appended yet |
| `Append(solver)` | Appends the accepted state as the next cut. The solver must be the one the recorder was created with, or one restored from it (same mesh, same number of tags) |
| `Publish()` | Completes the tracks over all cuts, writes the two surface tables, seals the series and renames it into place. Returns the identity of the series, to be recorded out of band. Needs at least one cut |
| `Abandon()` | Removes the partial directory; nothing is published. The destructor abandons an unpublished series |
| `cuts()`, `published()` | Cuts appended so far; whether the series is published |
| `tracked()` | The tracked cuts so far (speeds are filled by `Publish`); empty when tracking is off |
| `cells_by_region()` | Number of cells of each region code, summed over the cuts so far |

`SeriesRunInfo` fields: the identifier tokens `run_id`, `code_revision`, `code_tree_digest` (64 lowercase hex), `compiler` (free text), `frame`, `origin`, `clock`, `eos`, `composition`; `tag_names` (one per tag); `capabilities` (bit i of the mask is entry i) and `capability_mask` of every cut; `scope`, the scope token of every cut; `config_text`, the resolved configuration stored as `config.txt` (strict `key=value` text in ascending key order with a `schema` key); `track` (default true; when false no surface is looked for); and `tracker` and `regions`, the options of the tracker and of the region map. The recorder replaces the gas constants and the symmetry of the angular boundaries in the tracker options by those of the solver.

Until `Publish` succeeds only the archive writer's partial directory exists, which no reader accepts.

**With a solver on several processes** (step MP3) every process creates a recorder, and `Create`, `Append` and `Publish` are collective. The root tracks, classifies and writes; every process receives the same `Status` and the same identity. `tracked()` and `cells_by_region()` are filled on the root only. A solver with another group than the first is refused.

**Failure behaviour.** Every refusal is an `Error` with a code; nothing is clamped or filled in. `Append` refuses with `Code::generation_conflict`, **without** spoiling the series, a state whose generation does not exceed that of the last cut: a state that no accepted step produced (E4, "Write diagnostics from a rejected state"). Any other failure of `Append` or `Publish` abandons the series: the partial directory is removed and nothing is published.

### 12.8 The analysis headers

Namespace `AMPS::MHD::Analysis`, target `amhd_analysis`. These are read-only scoring operators: they call no solver code and no reference code, and nothing in them knows the solar wind. They are built in every configuration.

#### 12.8.1 `amps_mhd/analysis/ideal_jump.hpp`: jump relations in the frame of a normal

A surface has the unit normal n. The upstream state lies on the side n points to, and the surface moves with the laboratory speed V_s along +n. Components are (n, t, z): along n, along a tangent t in the plane of the problem, and along the third direction. Velocities are laboratory velocities; the shock-frame normal speeds are u_i = V_s − v_i·n (i = 1 upstream, 2 downstream). The energy density is E = p/(γ − 1) + ρ v²/2 + B²/(2μ0).

The seven jump quantities and their normal fluxes (B_n is continuous and is checked apart):

| Quantity | U | F |
|---|---|---|
| mass | ρ | ρ v_n |
| momentum n | ρ v_n | ρ v_n² + p + (B_t² + B_z² − B_n²)/(2μ0) |
| momentum t | ρ v_t | ρ v_n v_t − B_n B_t/μ0 |
| momentum z | ρ v_z | ρ v_n v_z − B_n B_z/μ0 |
| energy | E | (E + p + B²/(2μ0)) v_n − B_n (v·B)/μ0 |
| induction t | B_t | v_n B_t − v_t B_n |
| induction z | B_z | v_n B_z − v_z B_n |

The residual of a quantity is (F − V_s U) downstream minus upstream. The seven quantities belong to four equations (mass, momentum, energy, induction). The scale of an equation on a side is its largest operand, over its components, where the operands of a component are the absolute values of F and of V_s U. A residual is divided by the scale of its equation on each side, and the larger of the two quotients is the normalized residual (item 31, reading t as amended). A component whose four operands are all exactly zero vanishes by symmetry, and its residual must then be exactly zero.

| Name | Purpose |
|---|---|
| `JumpState` | `rho`, `p`, `vn`, `vt`, `vz`, `Bn`, `Bt`, `Bz` (SI) |
| `Physical(s)` | ρ > 0, p > 0 and every component finite |
| `FastSpeedAlongNormal(s, gamma, mu0)`, `NormalAlfvenSpeed(s, mu0)` | c_f along the normal and the normal Alfvén speed [m s⁻¹] |
| `Obliquity(s)` | θ_Bn in [0, π/2], by `atan2` |
| `EntropyFunction(s, gamma)` | ln(p/ρ^γ) |
| `JumpQuantity`, `kJumpQuantities` = 7, `JumpQuantityName`, `JumpEquation` | Quantity indices; the equation of a quantity (0 mass, 1 momentum, 2 energy, 3 induction) |
| `ComputeJumpResidual(up, down, V_s, gamma, mu0)` | `JumpResidual`: absolute residuals, both side scales, the normalized residual, the quotient by the component's own operands (diagnostic), the quotient by the larger side scale (`normalized_either_side`, the normalisation of the reference package), the worst of each with its quantity, `symmetric_exact`, and the continuity of the normal field |
| `ComputeFrameResidual(up, down, V_s, gamma, mu0)` | `FrameResidual`: the same jump in the frame that moves with the surface, each equation over its largest flux on either side (reported beside the laboratory form). The library judges neither form. Since the owner's decision of 21 December 2026 (DECISIONS item 33) the rows `track.jump.conservation`, `track.fault.through_jump` and `track.fault.same_plateau` judge this one against 5%, and write the two laboratory quotients as reported numbers |
| `MassJumpSpeed(up, down)` | (ρ2 v_n2 − ρ1 v_n1)/(ρ2 − ρ1); NaN for equal densities |
| `ShockClass`, `ShockClassName`, `Admission` | The admission classes and the numbers behind them |
| `ClassifyFastShock(up, down, V_s, gamma, mu0, equality_tolerance)` | The inequalities of §13: u1 > c_f1, c_f2 > u2, u2 > v_An,2 (in absolute value), 1 < ρ2/ρ1 < (γ + 1)/(γ − 1), and a positive entropy jump. Characteristic equality and the switch-on limit are classes of their own, reported before any inequality |
| `JumpRoot`, `SolveFastJump(up, V_s, gamma, mu0)` | The tracker's own solver of the ideal fast jump: the downstream state, the compression X, its bracket and the bisection count. `Code::nonphysical` for an unphysical upstream state; `Code::invalid_input` when u1 ≤ 0, γ ≤ 1 or μ0 ≤ 0; `Code::singular` when the scan finds no root or more than one |

`ShockClass` values: `fast_shock`, `upstream_not_superfast`, `downstream_not_subfast`, `downstream_not_superalfvenic`, `compression_out_of_range`, `entropy_not_increasing`, `characteristic_equality`, `switch_on_limit`, `nonphysical_state`. The ideal root is reported beside a measured state and never in its place (§13: "Never replace the simulated downstream plasma with a jump reconstruction"). A state with ρ ≤ 0, p ≤ 0 or a non-finite component is refused with `Code::nonphysical` where a `Result` is returned; the plain functions return a quiet NaN.

#### 12.8.2 `amps_mhd/analysis/meridian_tracker.hpp`: compression layers, the shock front and the material boundary

The tracker follows surfaces along radial columns of a spherical mesh (§13; item 30, definitions 6, 7 and 9; item 31, readings t and u). It takes cell primitives, `TrackerField` (`time_s`, `rho`, `p`, `v_r`, `v_theta`, `v_phi`, `B_r`, `B_theta`, `B_phi` and an optional `tag`), indexed `mesh.cell(i, j)`.

- **Compression.** The indicator is −div v by centred differences across the detection width w (w/2 cells to each side, in r and in θ, with the parity of an axis or mirror boundary). A *candidate* is a local maximum of the indicator along a column where the velocity drop across the stencil is at least `seed_speed_fraction` of the local fast speed and the total pressure differs across the stencil; the low-pressure side is upstream. All candidates are kept. The *layer* of a candidate is the contiguous run of cells around the maximum where the indicator is at least `layer_edge_fraction` of the maximum. Two positions are tracked: the gradient-weighted centre and, apart, the pressure midpoint.
- **Ridge.** Layers of neighbouring columns that overlap or touch in radial index belong to one ridge. A ridge with two layers in one column is *folded*: every point of it is flagged and carries no state.
- **Shock front.** In each column, the outermost candidate whose upstream side lies outward. Its normal is proportional to e_r − (d ln r_s/dθ) e_θ, with the slope from a quadratic least-squares fit of ln r_s over the columns within `surface_fit_half_width`. Its normal speed is (dr_s/dt) n_r; dr_s/dt comes from a least-squares parabola in time through neighbouring cuts, centred where possible and one-sided otherwise. The speed from the mass jump is recorded apart.
- **Sides.** Along the column, on each side of the layer: a margin of half the detection width, then `quiet_cells` cells, then `gap_cells`, then `fit_cells` cells. Each set is fitted by a straight line in ln r and evaluated at the tracked radius (density and pressure in their logarithms, the radial field as r² B_r). The quiet-cell fit is the reported state; the other is the independent one. A set that leaves the mesh is a missing side; a fit that would cross another layer or the band of the material boundary blocks the point. No plateau is invented.
- **Material boundary.** The outermost crossing of the tag fraction through 1/2, bracketed by the 0.9 crossing inside it and the 0.1 crossing outside it. A tracer edge alone does not certify a contact; the jumps across it are recorded for the caller to judge.
- **Second reading of the front** (DECISIONS item 40; item 31, reading ae; **development, not qualified**). Computed only when `surface_fit_half_angle_rad` is positive, and then beside the reading above: no number, status or state of the first reading changes.
  - *Second normal:* the same quadratic fit of ln r_s against θ, over the columns of the ridge whose centroid angle lies within the half-angle of the column's own (times 1 + 1e-9), mirrored across a symmetric boundary. A fixed number of columns covers half the angle on a mesh of half the width; a fixed angle means the same on every mesh. With a half-angle of k column widths the first k columns next to the axis have 2k samples, because the centroid angle of a column there lies beyond its mid-angle; every other column away from an open boundary has 2k + 1.
  - *Second normal speed:* the same rate dr_s/dt times the radial part of the second normal.
  - *Upstream state of the two numbers below:* the far upstream fit, the independent set of `fit_cells` cells beyond the quiet cells and the gap (the owner's decision of 24 December 2026, DECISIONS item 41). The first reading keeps the quiet-cell fit.
  - *Second obliquity:* θ_Bn of the field of that upstream state with the second normal.
  - *Compression from the jump conditions:* X of `SolveFastJump` for that upstream state in the frame of the second normal and the second normal speed. It is the density ratio of the ideal fast shock that moves with the tracked speed into the tracked upstream state. **It is not a measurement of the plasma behind the front,** and the downstream state of a point stays the fitted one everywhere (§13 of the proposal).
  - *What it rests on:* the upstream pressure. The quiet cells start two cells beyond the layer; where the layer has a tail they still hold a remainder of the downstream pressure, which across a strong shock can exceed the upstream pressure many times. A known-answer run with the quiet-cell fit gave an ideal jump 19% off while the normal and the speed were right, which is why the far fit is used (see the known-answer rows in [Section 12.12](#1212-verification-the-group-solar)). The far cells reach `quiet_cells` + `gap_cells` + `fit_cells` cells beyond the margin, and the reading assumes a smooth upstream that far.
  - *What is missing* is named by `second` (`SecondReading`), the first reason that applies: `off`, `no_normal`, `no_speed`, `no_sides`, `no_root`, `ok`. A missing number is NaN.

| Name | Purpose |
|---|---|
| `AngularEdge` | `symmetric` (axis or mirror: stencils are mirrored) or `open` (stencils are shortened) |
| `TrackerFault` | **Tests only:** `none`, `fit_through_jump`, `same_plateau` |
| `TrackerOptions` | `gamma` (5/3), `mu0`, `detection_width` (4), `quiet_cells` (4), `gap_cells` (1), `fit_cells` (6), `layer_edge_fraction` (0.01), `seed_speed_fraction` (1e-3), `surface_fit_half_width` (6), `surface_fit_half_angle_rad` (0: no second reading; finite and ≥ 0), `speed_fit_half_width` (3), `equality_tolerance` (1e-9), `lower`, `upper` (both `symmetric`), `fault` |
| `SecondReading`, `SecondReadingName` | State of the second reading of a front point: `off`, `no_normal`, `no_speed`, `no_sides`, `no_root`, `ok` |
| `TrackStatus`, `TrackStatusName` | `resolved`, `no_candidate`, `folded`, `side_missing`, `crosses_layer`, `sides_not_distinct`, `normal_unresolved`, `speed_unresolved` (set by `Complete`), `bracket_missing`; the first reason that applies is reported |
| `TrackComponent` | Order of a side state: ρ, p, v_r, v_θ, v_φ, B_r, B_θ, B_φ |
| `CompressionCandidate` | One candidate: column, peak and layer cells, upstream direction, clipping, peak indicator [s⁻¹], velocity drop, centre [m], ridge |
| `ShockPoint` | One column of the front at one cut: status, position, pressure midpoint, normal, the four side states, and, after `Complete`, the speeds, the states in the frame of the normal, compression, obliquity, mass-jump speed, admission, the jump residuals by the measures of `ideal_jump.hpp`, and the ideal root beside them; with the second reading also `second`, `normal2_points`, `slope2`, `normal2_r`, `normal2_theta`, `normal_speed2_m_s`, `obliquity2_rad` and `compression_jump` |
| `ContactPoint` | One column of the material boundary: crossing radius, the 0.9 and 0.1 bracket, the band cells, mixing width, normal, material velocity, the states on both sides, and, after `Complete`, the speeds and the material normal velocity |
| `TrackedCut` | Everything found in one cut: time, detection width, margin, candidates, ridges, `front` and `contact` (one entry per column) |
| `MeridianTracker::Create(mesh, options)` | `Code::invalid_input` for a mesh that is not spherical or options out of range |
| `Detect(field)`, `Detect(field, width)` | Candidates, ridges, front and material boundary of one cut, with the detection width of the options or another even width ≥ 2 |
| `Complete(&cuts)` | Speeds, rotated states, admission and jump tests of every cut; the cuts must be in strictly ascending time and come from `Detect` of this tracker |
| `AtFixedAngle(mesh, per_column, available, theta_rad)` | A per-column quantity at a fixed angle (definition 6): linear interpolation between the two nearest cell-centroid angles; below the first centroid or above the last the value of the nearest column, without extrapolation. NaN unless both columns used have a value |

Failure behaviour: wrong array sizes, non-finite values, ρ ≤ 0 or p ≤ 0 are refused (`Code::invalid_input`, `Code::nonphysical`). Everything that concerns a surface is reported in the point's status; a point that is not `resolved` carries NaN in every state it could not establish.

#### 12.8.3 `amps_mhd/analysis/region_map.hpp`: region codes, validity and flags

`ClassifyRegions(mesh, cut, tag, radial_fallback, conical_fallback, options)` gives the records `region`, `valid` and `flags` of one cut from a `TrackedCut` of the same mesh (Appendix C2; item 31, reading w). `tag` is the tag fraction per cell (empty: every cell is untagged); the two fallback arrays mark, per radial and per conical face, where the face solver took its flagged substitute (either may be empty). `RegionOptions` holds `tag_ejecta` = 0.9 and `tag_ambient` = 0.1, the bracket of the material boundary. The result, `RegionMap`, holds the three per-cell arrays and `cells_by_region`.

A cell is classed by the **first** rule that applies:

1. transition (4): the cell lies in a compression layer of its column widened by the tracker's margin on both sides, or in the band of the material boundary, or its tag fraction lies strictly between `tag_ambient` and `tag_ejecta`;
2. tagged ejecta (3): its tag fraction is at least `tag_ejecta`;
3. in a column whose shock front is resolved: compressed sheath (2) inside the front, smooth ambient (1) outside it;
4. in a column without any compression candidate: smooth ambient (1);
5. in a column with candidates but without a resolved front: smooth ambient (1) outside the outermost widened layer, unresolved (5) inside it.

"Resolved" means resolved in space: status `resolved`, or `speed_unresolved`, which only lacks a neighbouring cut. The map of a cut is therefore the same before and after `Complete`.

| Code | Constant | Region | `valid` |
|---|---|---|---|
| 0 | `kRegionUnknown` | unknown (never produced) | 0 |
| 1 | `kRegionAmbient` | smooth ambient | 1 |
| 2 | `kRegionSheath` | compressed sheath | 1 |
| 3 | `kRegionEjecta` | tagged ejecta | 1 |
| 4 | `kRegionTransition` | transition | 0 |
| 5 | `kRegionUnresolved` | unresolved | 0 |

| Bit | Constant | Set when |
|---|---|---|
| 0 | `kFlagCutByFront` | the tracked radius of a resolved front lies in the cell |
| 1 | `kFlagCutByContact` | the tracked radius of a resolved material boundary lies in the cell |
| 2 | `kFlagAxisLimit` | the cell touches the polar axis (its first angular face is at 0 or its last at π) |
| 3 | `kFlagMissingSupport` | a transition cell of a column that has a compression layer but no resolved front, or a material boundary that was found but is not resolved, whatever the reason |
| 4 | `kFlagSolverFallback` | at least one of the four faces of the cell is marked in a fallback array |
| 5 | `kFlagShockSwitch` | at least one of the four faces of the cell is marked in a switch array passed to `MarkShockSwitch`: a face to which the shock-front switch gave the two-wave flux ([Section 12.3.1](#1231-the-shock-front-switch)) |

This reading of bit 3 is recorded in the second amendment of item 31, reading w, for the owner's review. Failure behaviour: `Code::invalid_input` for arrays whose size does not fit the mesh, a tracked cut of another mesh, or thresholds outside 0 < `tag_ambient` < `tag_ejecta` < 1.

`ClassifyRegions` sets bits 0 to 4. Bit 5 is added to a finished map by a call of its own, `MarkShockSwitch(mesh, radial_switched, conical_switched, map)`. It sets `kFlagShockSwitch` in `map->flags` for every cell of `mesh` that has a marked face among its four faces (radial faces i and i + 1 of column j, conical faces j and j + 1 of row i) and changes nothing else of the map. `radial_switched` has one entry per radial face (`mesh.radial_face`) and `conical_switched` one per conical face (`mesh.conical_face`); any nonzero entry marks the face, and either array may be empty and then marks no face. It returns `Code::invalid_input`, and leaves the map unchanged, when `map` is null, when its flags do not have one entry per cell, or when a non-empty array does not have one entry per face of its kind. Appendix C2 lists "cut cells, fallbacks, axis limits and missing support"; bit 5 is the sixth flag that item 35 adds (departure 6).

No row of item 30 or of item 35 judges the region codes, the validity mask or the flags. The diagnostics under `cap.switch.` read bit 5 without a vote ([Section 12.12](#1212-verification-the-group-solar)).

#### 12.8.4 `amps_mhd/analysis/cap_metrics.hpp`: measures of a driven cap

The measures of item 30, definitions 6 to 8, as read in item 31, reading y and its three additions: values at fixed polar angles, the inventories of the sheath between the material boundary and the front, the difference of two runs, and the mass balance of the moving sheath volume of a sector. It is read-only arithmetic on plain inputs. It knows nothing of the solver, of the archive or of any problem pack: the caller fills the structures, and the campaign scorer (`tests/test_solar_campaign.cpp`, [Section 12.12](#1212-verification-the-group-solar)) fills them from a series archive through the standalone reader. No gate lives here; the functions return measured values and the caller judges them. Sources `analysis/cap_metrics.cpp`, target `amhd_analysis`.

**Geometry.** A spherical-meridian mesh is given by its radial faces (Nr + 1, ascending, [m]) and its polar faces (Ntheta + 1, ascending, [rad]). A cell array holds one value per cell with the index k = i · Ntheta + j, where i is the radial and j the polar index. A **column** is the set of cells of one j. The stored arrays (mass [kg], radial momentum [kg m s⁻¹], stored energy [J]) are cell totals, so an inventory is a plain sum.

**Definitions.**

- *Fixed angle* (definition 6). The centre angle of a column is the mean of its two face angles. A quantity is evaluated at a fixed angle by linear interpolation between the two centre angles that bracket it. An angle below the first centre or above the last takes that centre alone, without extrapolation; 0° takes the first column. An angle that coincides with a centre to within `kCapCentreTolerance` of the column width takes that column alone, so that a sample never depends on a neighbour without weight.
- *Sheath* (definition 8). The volume of a column between the tracked material boundary r_c and the tracked front r_s. A cell [a, b] counts with the fraction of its volume that lies between the two radii, f = (min(b, r_s)³ − max(a, r_c)³) / (b³ − a³), and 0 where this is negative. At a fixed angle an inventory is per unit solid angle [quantity sr⁻¹]: the column sum over the solid angle of the column, dΩ_j = 2π (cos θ_j − cos θ_(j+1)), interpolated as above. For a sector of leading columns it is the sum over those columns [quantity], and it exists when every one of them has both surfaces valid. The **layer** variants leave out the part of the sheath that lies within 5%, 10% and 20% of the local thickness from the material boundary (`kCapLayerFractions`; the pre-declared layer diagnostics of item 30). The local thickness is r_s − r_c of the column itself.
- *Scored sample* (definition 7). A fixed angle of one cut is scored when the front and the material boundary are valid in both columns of the stencil, the limits of both sides of both surfaces exist, the front has its normal speed, compression and obliquity, and the thickness exceeds the combined width: the two extraction widths plus the two location errors, each interpolated to the angle.
- *Moving volume.* The mass balance of the sheath of a sector, whose boundaries move. With n the unit normal of a surface (n_r > 0), the area of the surface inside a column is r² dΩ / n_r. Mass enters through the front at ρ_u (V_n − v_u·n) per unit area, with V_n the normal speed of the front and (ρ_u, v_u) its upstream quiet limit. Mass enters through the material boundary at ρ_o (v_o·n − W_n) per unit area, with W_n its normal speed and (ρ_o, v_o) the quiet limit on its outer side. Mass leaves through the conical face that bounds the sector at the mean density of the two cells beside the face times their mean polar velocity (the product of the two means), over the part of the face between the two radii, each radius the mean of the two columns beside the face. A face of the radial interval [a, b] counts with the fraction (min(b, r_s)² − max(a, r_c)²) / (b² − a²) of its area, and the area of a conical face is π (b² − a²) sin θ_face. The balance of an interval is the change of the remapped sheath mass less the three rates integrated by the trapezoid rule, divided by the sum of the absolute values of the two inventories and of the three transfers.

**Constants and types.**

| Name | Contents |
|---|---|
| `kCapLayerFractions` | `{0.05, 0.10, 0.20}`: fractions of the local thickness left out next to the material boundary in the layer variants |
| `kCapCentreTolerance` | `1e-12`: an angle within this fraction of the column width of a centre angle takes that column alone |
| `kCapNaN`, `kCapNaN3`, `kCapNaN33` | "Does not exist": the default of every number of the structures below, singly and as the arrays of the inventories and of the layer variants |
| `CapInventory` | `kCapMass` = 0, `kCapRadialMomentum` = 1, `kCapStoredEnergy` = 2, `kCapInventories` = 3: the order of the three sheath inventories |
| `CapGrid` | `r_face_m` (Nr + 1, ascending, > 0 [m]), `theta_face_rad` (Ntheta + 1, ascending [rad]); `nr()` and `ntheta()`, 0 for an empty face list |
| `CapSurface` | One tracked surface in one column of one cut: `valid` (tracked and resolved in this column), `limits` (the limits of both of its sides exist), `radius_m`, `extraction_width_m`, `location_error_m`, `normal_r`, `normal_theta` (unit normal, n_r > 0), `normal_speed_m_s`, `compression` (front: ρ₂/ρ₁), `obliquity_rad` (front: θ_Bn upstream), `side_rho_kg_m3`, `side_v_r_m_s`, `side_v_theta_m_s` (the limit state used by the moving volume: the upstream quiet limit for the front, the quiet limit on the outer side for the material boundary). A number that does not exist is NaN |
| `CapCut` | `time_s`; `front` and `contact` (Ntheta surfaces each; `contact` is the material boundary); `arrays`, three pointers to the cell totals in the order of `CapInventory`. A null pointer is allowed where the inventories are not wanted; they are then NaN |
| `AngleStencil` | `j_low`, `j_high`, `w_low`, `w_high`, `angle_rad`: the two columns and weights of a fixed angle. `j_low == j_high` with weights 1 and 0 when one centre is used alone; otherwise `j_high` is `j_low + 1` and the two weights are not negative and add up to one |
| `CapSampleStatus` | Why a sample is or is not scored, in the order in which the conditions are examined: `scored`, `no_contact` (the material boundary is not valid in a column of the stencil), `no_front`, `no_limits` (a limit of a side of a surface is missing), `front_incomplete` (the front is valid but its normal speed, compression or obliquity does not exist), `not_separated` (the thickness does not exceed the combined width) |
| `CapSample` | The values of one fixed angle of one cut: `status`, `front_radius_m`, `contact_radius_m`, `normal_speed_m_s` (of the front), `compression`, `obliquity_rad`, `thickness_m` (r_s − r_c), `combined_width_m`, `separation_ratio` (thickness over combined width), `inventory` (per unit solid angle, in the order of `CapInventory`) and `layer[f][q]` (inventory q with the fraction `kCapLayerFractions[f]` left out). Every number is NaN until it is filled, so a sample that was never evaluated does not compare as agreement |
| `CapSector` | `exists` (every column of the sector has both surfaces valid), `inventory`, `layer` |
| `CapDifference` | `front_radius`, `contact_radius`, `normal_speed`, `compression`, `obliquity_rad`, `thickness`, `inventory`, `layer`: the differences of `CompareSamples` |
| `CapSheathRates` | `exists`, `mass_kg` (remapped sheath mass), `front_kg_s` (entering through the moving front), `contact_kg_s` (entering through the material boundary), `cone_kg_s` (leaving through the conical face). `exists` is true when every column of the sector has both surfaces valid with limits, a normal whose radial component is positive, a normal speed and a limit state, and the column beyond the conical face has both surfaces valid (only its two radii are used) |
| `CapMassBalance` | `change_kg` (later mass less earlier mass), `front_kg`, `contact_kg`, `cone_kg` (integrated rates, trapezoid rule), `residual_kg` = change − front − contact + cone, `scale_kg` (the sum of the absolute values of both masses and of the three integrated transfers), `relative` (the absolute residual over the scale; 0 when the scale is 0) |

**Functions.**

| Signature | Behaviour |
|---|---|
| `double CapCentreAngle(const CapGrid& grid, std::size_t j)` | Centre angle [rad] of column j, the mean of its two face angles; j < Ntheta |
| `double CapColumnSolidAngle(const CapGrid& grid, std::size_t j)` | Solid angle [sr] of column j around the axis |
| `double CapShellFraction(double a_m, double b_m, double r_inner_m, double r_outer_m)` | Fraction of the volume of the radial cell [a, b] between the two radii; 0 when the interval is empty or reversed |
| `Result<AngleStencil> FixedAngleStencil(const CapGrid& grid, double angle_rad)` | The stencil of definition 6. `Code::invalid_input` for a grid that is not a mesh or an angle that is not finite |
| `Result<double> CapColumnInventory(const CapGrid& grid, const std::vector<double>& values, std::size_t j, double r_inner_m, double r_outer_m)` | Sum over column j of the values times the fraction between the two radii [unit of the array]. `Code::invalid_input` for an array of the wrong length, j outside the mesh, or radii that are not finite |
| `const char* CapSampleStatusName(CapSampleStatus s)` | The name of a status |
| `Result<CapSample> EvaluateFixedAngle(const CapGrid& grid, const CapCut& cut, const AngleStencil& stencil)` | Evaluates one fixed angle. The radii, the thickness and the inventories exist as soon as both surfaces are valid in both columns; the speed, the compression and the obliquity as soon as the front is |
| `Result<CapSector> EvaluateSector(const CapGrid& grid, const CapCut& cut, std::size_t sector_cells)` | The inventories of the sector of the columns j < `sector_cells` |
| `double CapRelativeDifference(double value, double reference)` | The absolute difference over the absolute reference. NaN when an operand does not exist; with a zero reference, 0 when the values agree and infinite when they do not |
| `CapDifference CompareSamples(const CapSample& sample, const CapSample& reference)` | Every difference relative to the reference value, as above, except the obliquity, which is the absolute difference in radians |
| `Result<CapSheathRates> SheathMassRates(const CapGrid& grid, const CapCut& cut, std::size_t sector_cells, const std::vector<double>& rho, const std::vector<double>& v_theta)` | The sheath mass of the sector and the three rates in one cut. `rho` [kg m⁻³] and `v_theta` [m s⁻¹] are cell arrays of the same cut. The sector must leave one column beyond its conical face (`sector_cells` < Ntheta) |
| `Result<CapMassBalance> SheathMassBalance(const CapSheathRates& earlier, double earlier_s, const CapSheathRates& later, double later_s)` | The balance of the interval between two cuts. `Code::invalid_input` unless both sets of rates exist and the later time is larger than the earlier one |

**Failure behaviour.** `Code::invalid_input` for:

- inputs that do not describe a mesh: fewer than two faces, faces that do not ascend, a first radius that is not positive, polar faces outside [0, π];
- arrays or surface lists of the wrong length, and a missing mass array where the moving volume needs it;
- a sector that is empty or not inside the mesh;
- a valid surface whose radius is not positive and finite, and a surface with limits whose extraction width or location error is not finite or is negative;
- a stencil that is not one column with weight one or two neighbouring columns with non-negative weights that add up to one.

What is merely absent is not an error. A sample that cannot be scored is returned with the reason in `status` and NaN in what does not exist; a front that is valid but has no normal speed, compression or obliquity is the status `front_incomplete`. Rates of the moving volume that cannot be formed, for instance because a normal has no positive radial component, are returned with `exists` false.

**Its test.** `tests/test_cap_metrics.cpp` (test `analysis.cap_metrics`, group `analysis`, target `amhd-test-cap-metrics`) checks every function against closed forms of spherical geometry, hand-computed dyadic numbers and the mass conservation of a moving control volume. It was written from this header by an engineer who did not write the module, and it calls no function of the module to form an expectation. It is a counted-check program outside every receipt group, like `analysis.region_map`. It covers the arithmetic of the measures; it does not show that the tracker supplies them with correct surfaces, and no cap run has yet supplied a scored sample (`STATUS.md`).

### 12.9 Running a cap with `amhd-run`

**EXPERIMENTAL**, like the rest of this chapter. In a build with `AMHD_SOLAR=1` the `amhd-run` driver of [Chapter 6](#6-the-amhd-run-driver) has a third path, for the profile `solar-cap-1` (`apps/run_solar.cpp`; item 31, reading v). Its runs are not verification evidence. A build with `AMHD_SOLAR=0` compiles none of this path; there `solar-cap-1` is refused with exit status 2 as not enabled, and no output directory is created.

#### 12.9.1 Arms

A run has one **arm**, with the transport its deck states: `full`, the coupled cap, or `columns`, matched radial columns. With `--compare-columns` it has two arms: the deck must state `transport=full`, and the second arm is the same deck with `transport=columns`. The two arms advance in lockstep (`MeridianSolver::AdvanceLockstep`), so that they differ by the lateral coupling alone. An arm is named by its transport, and its files carry that name. Every arm also carries the ledger of the fixed 35° sector (`Solar::CapSectorCells`).

#### 12.9.2 Command lines

```text
amhd-run --input DECK --output DIR                                  # one arm
amhd-run --input DECK --output DIR --compare-columns                # the arms full and columns in lockstep
amhd-run --input DECK --output DIR --max-outputs N                  # stop cleanly after N outputs
amhd-run --input DECK --output NEW_DIR --restart BUNDLE --restart-identity HEX   # resume one arm
```

A program built with `AMHD_MPI=1` takes the same command lines behind `mpirun -np N`, with `--grid PRxPTHETA` as a further option ([Section 11.11.11](#111111-several-processes)).

`--compare-columns` takes no value and may be given once; every other option takes one value and may be given once. `--compare-columns` exists for `solar-cap-1` only; the planar and the meridian paths refuse it with exit status 2. `--max-outputs` takes a count from 1 to 10000. `--restart` and `--restart-identity` must be given together, and not together with `--compare-columns`. `DIR` must not exist; its last component is created with one exclusive `mkdir`, as in [Section 11.11.1](#11111-what-the-program-does).

The order of the checks: the deck is parsed with `CapDeckSchema()`; `nr` × `ntheta` may not exceed 2²⁴ cells; the deck is resolved; mesh and problem are built; the arms and the output schedule are checked (at most 10000 outputs); the program computes the SHA-256 of its own file; a restart is read and checked; the solvers are created or restored. Only then is `DIR` created. A refusal before that point leaves no output directory.

#### 12.9.3 Deck keys of `solar-cap-1`

The deck is the strict `key=value` file of [Section 4.8](#48-amps_mhdconfighpp-the-strict-configuration-parser-appendix-b1) with `schema=amhd-run-1`. The card of proposal Appendix B1 has 40 keys, and the parser refuses an unknown key, a missing key, a duplicate, a unit mismatch and a value outside its range. That includes every earlier spelling of a density-only gain. Beside the 40 keys of the card the schema has the two optional keys of the shock-front switch (DECISIONS item 35, departure 3; table below); every other key is unknown.

**Keys a deck states** (item 31, reading s; none has a default):

| Key | Unit | Range | Meaning |
|---|---|---|---|
| `drive` | – | `none`, `uniform`, `localized` | The drive of the cap |
| `balance` | – | `steady-wind-1`, `none` | Equilibrium subtraction against the quiet wind on or off |
| `transport` | – | `full`, `columns` | The coupled cap or matched radial columns |
| `solver` | – | a registered face solver (`hll`, `hlld`) | Face solver |
| `induction` | – | `uct-` followed by the solver token | The edge-voltage rule; it takes its weights from the face solver, so the two keys are paired and a mismatch is refused |
| `reconstruction` | – | `mc`, `constant` | Order 2 or 1 |
| `nr`, `ntheta` | – | 2 to 1048576 each; `nr` × `ntheta` at most 16777216 | Cells along r and θ |
| `r_max_m` | m | 50 R☉, or that range extended by whole cells ([Section 12.6](#126-amps_mhdproblemssolar_deckhpp-the-deck-solar-cap-1)) | Outer radius |
| `cfl` | – | above 0, at most 1 | Courant number |
| `max_halvings` | – | 0 to 30 | Retries of a rejected step |
| `stop_s` | s | > 0 | Stop time |
| `output_stride_s` | s | > 0; at most 10000 outputs | Output stride |
| `checkpoint_stride_s` | s | > 0 | Checkpoint stride |

**Keys fixed by problem version 1** ("Problem version 1 fixes the formulas, constants and profiles in sections 7-9"). Each is listed in `resolved.txt` with the value below. A deck may omit it, and a deck that states another value is refused. Other values of these constants stay available to code through `WindParameters` and `DriverParameters`.

| Key | Fixed value |
|---|---|
| `schema`, `problem` | `amhd-run-1`, `solar-cap-1` |
| `geometry`, `frame` | `spherical-axisymmetric`, `controlled-inertial` |
| `r_spacing`, `integrator` | `log`, `ssprk2` |
| `r_min_m` | 1739250000 (2.5 R☉) |
| `theta_min_rad`, `theta_max_rad` | 0 and 1.5707963267948966 (the equator) |
| `gamma` | 1.6666666666666667 |
| `gravity`, `gm_m3_s2` | `point-mass`, 1.3271244e20 |
| `heating` | `steady-wind-1` |
| `rho0_kg_m3`, `u0_m_s`, `alfven0_m_s` | 1e-14, 600000, 200000 |
| `inner`, `outer` | `driven-superfast`, `outgoing-superfast` |
| `lower_angle`, `upper_angle` | `axis`, `equator-reflect` |
| `start_s` | 0 |
| `pulse_duration_s`, `pulse_delta_u_m_s`, `pulse_gain` | 3600, 1400000, 2 |
| `core_angle_rad`, `edge_angle_rad` | 0.4363323129985824, 0.7853981633974483 |

**Keys of the shock-front switch** (item 35; item 31, reading aa; [Section 12.3.1](#1231-the-shock-front-switch)). Both are optional. A deck that states neither runs without the switch.

| Key | Unit | Range | Meaning |
|---|---|---|---|
| `shock_switch` | – | `none`, `pressure-jump-1`; default `none` | The shock-front switch. `resolved.txt` always lists it |
| `shock_switch_threshold` | – | finite and > 0; stated with `pressure-jump-1`, on a line of its own; never stated with `none` | The threshold ε of the sensor. It has no usable default: the schema value 0 means "not stated", so the resolved deck of a run without the switch lists `shock_switch_threshold=0` |

Refused, each with `Code::invalid_input` and so with exit status 2: `shock_switch=pressure-jump-1` without a line that states `shock_switch_threshold`; with the switch, a threshold of 0, a negative threshold (refused by the parser's range) and the literals `inf` and `nan` (refused by the parser as not finite); a stated `shock_switch_threshold` beside `shock_switch=none` or without `shock_switch`, whatever its value, 0 included; `shock_switch=pressure-jump-1` with `solver=hll`, because the switch replaces the face solver by `hll` at marked cells; and any other token of `shock_switch`. The campaign states `shock_switch=pressure-jump-1` with `shock_switch_threshold=5` for every case that uses the HLLD pair, except its two controls without the switch ([Section 12.12](#1212-verification-the-group-solar)).

The planar key `flux_correction` is not a key of this deck; a deck that states it is refused as an unknown key. What the deck cannot choose is listed in [Section 12.6](#126-amps_mhdproblemssolar_deckhpp-the-deck-solar-cap-1).

Output times are the multiples of `output_stride_s` below `stop_s`, then `stop_s`, by the rule of [Section 11.11.2](#11112-deck-keys-of-the-meridian-path).

#### 12.9.4 Output files

All times are seconds since the start of the run; all quantities are SI. `ARM` is `full` or `columns`.

| File | Content |
|---|---|
| `input.txt` | The input bytes, unchanged |
| `resolved.txt` | The canonical resolved deck: every key, the fixed ones included |
| `series-ARM.tsv` | One row per output time reached by the arm, and one row for the last accepted state of a refused run. Columns: the thirteen columns `t_s` to `max_flux_drift` of the meridian path ([Section 11.11.3](#11113-output-files-of-a-meridian-run)) with the two counters of the shock-front switch, `shock_cells` and `shock_faces` (`MeridianCounters`; zero in a run without the switch), inserted after `compatible_hll_edges`, fifteen columns in all; then `residual_<q>` and `scale_<q>` of the effective ledger of the whole domain for q = `mass_kg`, `pr_kg_m_s`, `ptheta_kg_m_s`, `lz_kg_m2_s`, `etot_J`, `flux_phi_Wb` and `tag<k>_kg` for every tag, then the same columns with the prefix `sector_` for the fixed sector |
| `restart/ARM/NNNNN/` | A checkpoint: one sealed bundle `amhd-restart-1` of the arm ([Section 11.11.5](#11115-the-restart-payload-amhd-restart-1)). `NNNNN` is the number of outputs reached |
| `restart/ARM/refused/` | Written only when the evolution is refused (exit status 1): the bundle of the last accepted state, marked `resumable=false`, which keeps the reason of the rejected candidate. In a comparison run both arms stand at the same last commonly accepted step |
| `restart.tsv` | One row per bundle written by this invocation, with the header `arm output t_s directory identity` (tab separated). `output` is the number of outputs reached, or the word `refused` |
| `manifest.txt` | [Section 12.9.5](#1295-manifest) |
| `ARM/` | The series archive `amhd-series-1` of the arm ([Section 12.10](#1210-the-series-archive-of-a-cap-run)) |

The series archive of an arm has cut 0 for the state this invocation starts from and one further cut for every output reached. It is published when the invocation ends, by a rename of a sealed partial directory, so an interrupted process leaves no directory of the arm's name. After a refusal during evolution the archive is published with the cuts reached; the refused state is not a cut. Proposal E2 reads `DIR/full/series.txt`.

#### 12.9.5 Manifest

`manifest.txt` is `key=value` text with the schema token `amhd-run-manifest-3`, or `amhd-run-manifest-4` for a run on several processes, with the further keys of [Section 11.11.11](#111111-several-processes). Keys in file order:

| Key | Value |
|---|---|
| `schema`, `problem`, `problem_name`, `geometry` | `amhd-run-manifest-3`; `solar-cap-1`; the name of the pack's object (`MeridianProblem::Name()`); `spherical-axisymmetric` |
| `input_sha256`, `resolved_sha256` | SHA-256 of `input.txt` and of `resolved.txt` |
| `executable`, `executable_sha256` | Path and SHA-256 of the running program |
| `mu0_H_m` | `1.25663706212e-6` |
| `solver`, `solver_description` | The face solver |
| `flux_correction` | `none`, always: no stage-flux correction exists in two dimensions, and the deck has no key that could ask for one (item 20, term 5) |
| `shock_switch`, `shock_switch_threshold` | `none` or `pressure-jump-1`; the threshold ε in the form of `%.17g` (`5` in the campaign, `0` without the switch). The switch is a second device that selects between two registered face solvers at the faces of marked cells and changes no flux formula (item 35) |
| `reconstruction_order`, `drive` | 1 or 2; the drive token |
| `compare_columns`, `arms` | `true` or `false`; the arm names, separated by commas |
| `subtract_equilibrium`, `gravity_gm_m3_s2`, `heating`, `passive_tags`, `quadrature_points` | The derived options of [Section 12.6](#126-amps_mhdproblemssolar_deckhpp-the-deck-solar-cap-1) |
| `polar_source` | `conical-face-centroid` or `volume-centroid` |
| `sector_cells`, `sector_upper_face_rad` | The cells of the fixed sector and the angle of its upper face [rad] |
| `boundary_inner`, `boundary_outer`, `boundary_lower`, `boundary_upper` | `inflow`, `outflow`, `axis`, `reflect` |
| `initial_data_contain_shock_jump`, `limitation_label` | The class of the initial data and its label (below) |
| `geometry_digest` | Digest of the face coordinates ([Section 11.11.5](#11115-the-restart-payload-amhd-restart-1)) |
| `source_revision`, `source_tree_digest`, `source_files`, `compiler` | The source identity of the build ([Section 12.10](#1210-the-series-archive-of-a-cap-run)) |
| `series_archive`, `series_schema` | `written`, `amhd-series-1` |
| `resumed_from`, `resumed_from_identity` | The bundle a resumed run started from, or `none` |
| `first_output`, `outputs_reached`, `outputs_total`, `run_complete` | As in [Section 11.11.4](#11114-manifest) |
| `restart_bundles_written` | Bundles written by this invocation, all arms |
| `<arm>_accepted_steps`, `<arm>_rejected_attempts`, `<arm>_solver_fallbacks`, `<arm>_face_solves`, `<arm>_shock_cells`, `<arm>_shock_faces` | Cumulative counters of the arm: accepted steps, rejected attempts, face-solver fallbacks, Riemann problems of the accepted steps, and the cells marked and faces switched by the shock-front switch (both 0 without it) |
| `<arm>_last_checkpoint_directory`, `<arm>_last_checkpoint_identity` | The last checkpoint written by this invocation, or `none` |
| `<arm>_refused_state_directory`, `<arm>_refused_state_identity` | The bundle `restart/ARM/refused` and its identity, or `none` |
| `<arm>_series_directory`, `<arm>_series_identity`, `<arm>_series_cuts` | The archive of the arm, its identity and its number of cuts |
| `wall_s`, `peak_resident_kB` | Wall seconds of this invocation; the peak resident memory of the process (0 if the system does not report it) |
| `scope` | `stage B, EXPERIMENTAL: the driven cap of the solar pack (DECISIONS.md items 20 and 30); non-rotating; serial; offline` |
| `exit_status`, `failure` | 0 or 1; the reason of a refusal, otherwise empty |

The block of `<arm>_` keys is written once per arm, in the order of `arms`.

**Run labels** (item 30, definition 13; item 31, reading v). A run with `drive=none` is recorded `initial_data_contain_shock_jump=false` with `limitation_label=none`. A driven run is recorded `unclassified` with the second label of item 29 ([Section 11.11.4](#11114-manifest)), word for word: the drive is a ramp, and no approved rule decides from the rise time whether a ramp drives its shock smoothly. The text of that label names a piston; reading v keeps it unchanged.

#### 12.9.6 Checkpoints and resuming

A **checkpoint** is the restart bundle of every arm. It is written for the initial state (`00000`), at the first output at or after each multiple of `checkpoint_stride_s` (to a relative margin of 1e-12), and at the last output this invocation reaches. A checkpoint is always taken at an output, so the checkpoint stride never changes the sequence of steps. `--max-outputs N` stops a run cleanly after N outputs of this invocation; its last output is a checkpoint, the exit status is 0 and the manifest has `run_complete=false`.

A run of **one arm** is resumed from a checkpoint with the same deck and the same executable into a new output directory, under the rules of the meridian path ([Section 11.11.6](#11116-stopping-and-resuming)): the identity of the bundle, `resumable=true`, the executable, the resolved deck, the face coordinates, the output schedule and the solver's own identity block are all compared, and any difference is exit status 2. The resumed run repeats the uninterrupted one bit for bit, within the limit stated in [Section 11.11.6](#11116-stopping-and-resuming). It writes a series archive of its own whose cut 0 is the checkpoint, and its `series-ARM.tsv` and `restart.tsv` hold the later outputs only.

A **comparison run is not resumed** by this program: the restart payload holds one arm, and `--restart` together with `--compare-columns` is refused. The checkpoints of a comparison run record the resolved deck followed by the line `compare_columns=true`, so a run of one arm refuses them as another configuration. The row `cap.restart.bitwise` restores both arms of a lockstep pair through the restart payload in a test program of its own (item 31, reading x); `amhd-run` does not offer that.

#### 12.9.7 Exit status

| Exit status | Meaning | What exists afterwards |
|---|---|---|
| 0 | The schedule was completed, or `--max-outputs` was reached | Complete output directory |
| 1 | The solver refused to continue in an arm (for example an inflow that is no longer superfast, an incoming characteristic at the outer boundary, or exhausted retries) | `series-ARM.tsv` has a row for the last accepted state, `restart/ARM/refused/` holds that state (`resumable=false`), `restart.tsv` lists it under `refused`, the archive of every arm is published with the cuts reached, and the manifest has `exit_status=1` and `failure` |
| 2 | Invalid or unsupported deck, command line or restart | No output directory |
| 3 | The system refused a resource: the output directory (or a file of that name) exists, a file-system operation failed, the restart bundle cannot be read, the program cannot hash its own file, or memory ran out | As in [Section 11.11.7](#11117-failure-behaviour). After a write failure the directory is incomplete and has no manifest |

Nothing is repaired, clipped or defaulted.

#### 12.9.8 Inspecting an archive with `amhd-inspect`

The identity of the archive of an arm is the manifest key `<arm>_series_identity`. Give it to `amhd-inspect` as the expected digest:

```text
amhd-inspect --series DIR/full/series.txt --print-identity
amhd-inspect --series DIR/full/series.txt --expected-digest HEX --verify-all
             [--report FILE.json] [--max-flux-imbalance X]
amhd-inspect --series DIR/full/series.txt --expected-digest HEX --replay-ledger
             [--report FILE.json] [--max-ledger-closure X]
```

`--print-identity` verifies the whole archive under its own SHA-256 and prints the identity; it cannot tell whether this is the archive you meant, which is why the other two modes require `--expected-digest`. `--verify-all` opens the series under the expected identity, runs the reader's complete verification and reports the magnetic flux imbalance. `--replay-ledger` re-adds the conservation ledger from the archive alone ([Section 12.10](#1210-the-series-archive-of-a-cap-run)). Without a limit option nothing is gated and the report says `not_applied`. Exit status 0: verified; 1: missing or invalid data, or a gate that was applied and not met; 2: a usage error or a report that cannot be written. The tool never writes into the archive, and an existing report is never overwritten. The full description of both modes, the report keys included, is in `archive/README.md` ("`amhd-inspect`" and "`--replay-ledger`: the independent replay of the conservation ledger").

#### 12.9.9 Worked example

The deck `examples/solar-cap-1.in` is the card of Appendix B1: all 40 keys in the order of the card, on 256×64 cells with `drive=localized`, `transport=full`, `balance=steady-wind-1`, `solver=hlld`, `induction=uct-hlld`, `reconstruction=mc`, `cfl=0.35`, `max_halvings=8`, `stop_s=10800`, `output_stride_s=60` and `checkpoint_stride_s=1800`. The commands below follow the code; they were not run for this manual, and no measured number is given (see [Section 12.1](#121-status-and-scope)). Run them from the library root with the programs of a build tree that has `AMHD_SOLAR=1`.

```text
amhd-run --input examples/solar-cap-1.in --output cap
```

The schedule has 180 outputs. If the run completes (exit status 0), `cap/` holds `input.txt`, `resolved.txt`, `series-full.tsv`, `restart.tsv`, `manifest.txt`, the checkpoints `restart/full/00000`, `00030`, `00060`, `00090`, `00120`, `00150` and `00180`, and the archive `cap/full/` with 181 cuts. The manifest has `drive=localized`, `arms=full`, `passive_tags=1`, `initial_data_contain_shock_jump=unclassified` and `flux_correction=none`. The card states neither key of the shock-front switch, so this run is without it: the manifest has `shock_switch=none` and `shock_switch_threshold=0`, and the columns `shock_cells` and `shock_faces` of `series-full.tsv` stay 0.

Run the same deck with the shock-front switch as the campaign states it, by appending its two keys to a copy of the card:

```text
cat examples/solar-cap-1.in > cap-switch.in
printf 'shock_switch=pressure-jump-1\nshock_switch_threshold=5\n' >> cap-switch.in
amhd-run --input cap-switch.in --output cap-switch
```

The manifest of `cap-switch/` then has `shock_switch=pressure-jump-1` and `shock_switch_threshold=5`, and the `record.bin` of each of its restart bundles has the layout `AMHDRST4`.

Verify the archive and replay its ledger:

```text
amhd-inspect --series cap/full/series.txt \
             --expected-digest "$(sed -n 's/^full_series_identity=//p' cap/manifest.txt)" --verify-all
amhd-inspect --series cap/full/series.txt \
             --expected-digest "$(sed -n 's/^full_series_identity=//p' cap/manifest.txt)" --replay-ledger
```

Stop after three outputs, then resume from the checkpoint of output 3:

```text
amhd-run --input examples/solar-cap-1.in --output cap-a --max-outputs 3
amhd-run --input examples/solar-cap-1.in --output cap-b \
         --restart cap-a/restart/full/00003 \
         --restart-identity "$(awk -F'\t' '$1 == "full" && $2 == "3" {print $5}' cap-a/restart.tsv)"
```

The first command ends with exit status 0 and `run_complete=false`; `cap-a/full/` has four cuts (the start and three outputs) and `restart.tsv` lists the checkpoints `0` and `3`. The archive `cap-b/full/` starts at 180 s, the time of output 3.

Run the coupled cap beside its matched columns:

```text
amhd-run --input examples/solar-cap-1.in --output cap-pair --compare-columns
```

`cap-pair/` then holds `series-full.tsv` and `series-columns.tsv`, the checkpoints under `restart/full/` and `restart/columns/`, and the two archives `cap-pair/full/` and `cap-pair/columns/`.

### 12.10 The series archive of a cap run

The format is the archive package's (`archive/README.md`): a sealed bundle whose identity is the SHA-256 of `series.txt`. The cap path writes one series per arm through `MeridianSeriesRecorder`.

```text
DIR/ARM/
  series.txt                     root metadata (closed set of 27 keys)
  index.tsv, SEALED              inventory and seal
  config.txt                     the resolved deck, plus run_arm, run_compare_columns, run_sector_cells
  grid/r_face_m.bin              radial faces [m]
  grid/theta_face_rad.bin        angular faces [rad]
  epochs/NNNNNNNNNN/epoch.txt    epoch header of cut NNNNNNNNNN (ten digits)
  epochs/NNNNNNNNNN/<name>.bin   the arrays of the cut
  epochs/NNNNNNNNNN/ledger.tsv   the ledger table of the cut
  tracks/surfaces.tsv            the surface table
  tracks/limits.tsv              the side-state table
```

**Root keys written by the cap path.** `frame=nonrotating-inertial-polar-axis-1`, `origin=controlled`, `clock=model-elapsed-seconds-1`, `eos=ideal-gas-constant-gamma-1`, `composition=unspecified`, `capabilities` = `fields`, `caches`, `regions`, `ledger`, `tracks` (mask 31 in every cut), the tag name `ejecta` for a driven run, and `potential` = `point-mass-cell-mean-1:` followed by GM. `run_id` is `solar-cap-1:` followed by the first 16 hex characters of the SHA-256 of `resolved.txt`, `:` and the arm. `code_revision`, `code_tree_digest` and `compiler` are the source identity below. `gamma` and `mu0_H_m` are the solver's. The scope token of every cut is `stage-B:experimental:serial:nonrotating`, and `stage-B:experimental:decomposed:nonrotating` for a run on several pieces. `config.txt` is the resolved deck with three added keys: `run_arm`, `run_compare_columns` and `run_sector_cells`, which the ledger replay reads. In a comparison run the arm `columns` keeps the deck's `transport=full`; `run_arm` names the arm.

**Arrays of a cut** (cell shape (Nr, Nθ), angular index fastest):

| Record | Unit | Source |
|---|---|---|
| `mass`, `pr`, `ptheta`, `lz`, `etot` | kg, kg.m/s, kg.m/s, kg.m2/s, J | The solver's arrays, bit for bit. `etot` is the stored energy: with gravity it contains the mass times the cell mean of the potential |
| `flux_r`, `flux_theta`, `flux_phi` | Wb | The solver's magnetic fluxes, bit for bit |
| `tag_mass_<q>` | kg | The solver's tag masses, bit for bit (one per tag) |
| `rho`, `p`, `v`, `B` | kg/m3, Pa, m/s, T | Caches from the solver's own recovery, components (r, θ, φ), the azimuthal one at the mean lever arm of the cell |
| `div_v` | 1/s | Surface sum of the normal velocity over the cell volume; a face velocity is the mean of the two neighbouring cells, and the cell's own value on a boundary face |
| `div_B` | T/m | The radial difference of the face fluxes plus their angular difference, each formed first, over the cell volume (the order is part of the definition: the amendment of reading w recorded at 21:49 CST) |
| `heat` | W/m3 | The prescribed heating of the cell over its volume |
| `region`, `valid` | 1 (u8) | [Section 12.8.3](#1283-amps_mhdanalysisregion_maphpp-region-codes-validity-and-flags), from the tracker's detection on the caches of the cut |
| `flags` | 1 (u32) | [Section 12.8.3](#1283-amps_mhdanalysisregion_maphpp-region-codes-validity-and-flags); bit 4 from the face-solver fallbacks of `SampleOperator()` on the state of the cut; bit 5 (`MarkShockSwitch`) from the switched faces of the same sample (`radial_switched`, `conical_switched`), all zero in a run without the shock-front switch |

**Flag bit 5, a departure from the words of item 35** (item 31, reading aa). Item 35 describes bit 5 as "a face of the cell was switched in the last evaluation of the accepted step". The recorder takes it, like bit 4, from the operator sample of the accepted state at the output time, which is the evaluation the next step starts from. Keeping the words of item 35 would need the marks of the second stage in the restart record, so that an archive continued from a restart stays bit for bit the same. No voting row reads bit 5; the diagnostics under `cap.switch.` do.

**Epoch header** (`epoch.txt`). The recorder sets `elapsed_s`, `accepted_steps` and `generation` of the state; `dt_s`, the last accepted time step; `cfl`, its Courant number measured on the state of the cut (the configured number times that step over the step bound of this state; zero when no step was taken); `min_rho_kg_m3` and `min_p_Pa` of the cut; `max_div_b_residual`, the solver's instantaneous relative flux imbalance; `fallbacks_total` and `rejections_total`, the cumulative counts of face fallbacks (`face_fallbacks`, which never counts a face switched by the shock-front switch) and rejected attempts; `scope` and `capability_mask`. The archive writer sets `ordinal`, `origin`, `grid_digest` and `predecessor_digest`.

**The ledger table, revision `amhd-ledger-1`.** Long form, one value per row, tab separated, with the header

```text
revision ledger region quantity unit t_start_s t_finish_s term value
```

The interval runs from the previous cut to this one. For cut 0 it has zero length, start equals finish and every transfer is zero.

| Column | Values |
|---|---|
| `ledger` | `effective` (what the update applied) or `raw` (the live operator, with the correction of the subtracted mode as its `equilibrium` term) |
| `region` | `domain` (all cells) or `sector` (the cells whose angular index is below `sector_cells`; effective only) |
| `quantity` | `mass` [kg], `pr`, `ptheta` [kg.m/s], `lz` [kg.m2/s], `etot` [J], `flux_phi` [Wb], `tag_<q>` [kg] (effective only), each the sum of the stored array of the same name (`tag_mass_<q>` for a tag) over the region |
| `term`, domain | `start`, `finish` (the solver's compensated sums); `inflow_inner`, `inflow_outer`, `inflow_lower`, `inflow_upper` (signed inflow through r_min, r_max, θ_min, θ_max); `source`; `equilibrium`; `residual`; `cumulative_residual`, `cumulative_scale` |
| `term`, sector | the same, with one `boundary` term (signed inflow through all boundaries of the sector, the internal conical face included) in place of the four inflows |

`source` is what the solver books as sources: the geometric sources and the gravitational force together (it does not book them apart), and the applied heating. `residual` is finish − start − inflows − source − equilibrium, formed from the differences of the solver's cumulative values at the two cuts. `cumulative_residual` and `cumulative_scale` are the solver's own ledger line since the start of its run, not of the series. Two further quantities have ledger `effective` and region `domain`: `heating` [J], term `booked`, the prescribed heating integrated over the interval whether or not it was applied; and `magnetic_flux_imbalance` [1], terms `max_relative` and `max_drift`, the solver's largest values after any step so far.

**How the terms close.** `amhd-inspect --replay-ledger` sums the stored arrays itself over the cells of each region and checks, for every interval between two consecutive cuts, every ledger and region present and every replayed quantity:

```text
inventory disagreement   |finish − S_k| / A_k             and, for k ≥ 1,   |start − S_(k−1)| / A_(k−1)
closure (k ≥ 1)          |S_k − S_(k−1) − T| / (A_k + A_(k−1) + sum of |each transfer term|)
```

S_k is the compensated sum of the array over the region in cut k, A_k the same sum of absolute values, and T the sum of the transfer terms (the four inflows or `boundary`, plus `source` and `equilibrium`). `heating` and `magnetic_flux_imbalance` are counted but not replayed; `residual`, `cumulative_residual` and `cumulative_scale` enter no quotient. The rules for 0/0, for missing blocks and for the gate are in `archive/README.md`. The replay has been tested only on ledgers that its test builds so that they close; its use on a ledger written by the solver is listed there under "Not tested".

**The surface tables.** Track 1 is the shock front and track 2 the material boundary; neither has a parent. A number that does not exist is written `NaN`, and nothing is filled in for a missing side. Speeds, classes and jump residuals are filled when the series is published, from the time fits over all cuts.

- `tracks/surfaces.tsv` (`amhd-surfaces-1`) has one row per cut and column in which the surface was found, resolved or not. Header:

  ```text
  revision ordinal t_s track_id parent_ids type branch column theta_rad theta_lo_rad theta_hi_rad valid reason
  radius_m pressure_midpoint_m normal_r normal_theta radial_speed_m_s normal_speed_m_s speed_fit speed_cuts
  classification compression obliquity_rad mass_jump_speed_m_s layer_inner_m layer_outer_m width_m
  fit_variation_upstream fit_variation_downstream jump_residual jump_residual_quantity jump_residual_either_side
  jump_residual_surface_frame jump_residual_far material_normal_velocity_m_s
  normal2_r normal2_theta normal2_points normal_speed2_m_s obliquity2_rad compression_jump second_reading
  ```

  (one tab-separated line in the file). `type` is `shock` or `contact`. `branch` is the ridge number of a front point (`none` without a ridge) and `0` for the material boundary. `valid` is 1 for status `resolved` and 0 otherwise, and `reason` is the `TrackStatusName`. `speed_fit` is `centered`, `one_sided` or `none`, and `speed_cuts` the number of cuts in that fit. `classification` is the `ShockClassName` of a front point whose jump was evaluated (`none` otherwise), and `material_boundary` for the material boundary. `fit_variation_upstream` and `fit_variation_downstream` compare the quiet-cell fit with the independent fit of each side. Every jump residual is reported by the three measures the tracker computes: the recorded one (`jump_residual`, with its quantity), the either-side one and the one in the frame of the surface; `jump_residual_far` is the recorded measure with the independent fits. For the material boundary, `layer_inner_m`, `layer_outer_m` and `width_m` hold the 0.9 and 0.1 crossings and the mixing width, and the columns that only a front point fills are `NaN` (`none` for `jump_residual_quantity`). `material_normal_velocity_m_s` is filled for the material boundary only. The last seven columns hold the second reading of the front ([Section 12.8.2](#1282-amps_mhdanalysismeridian_trackerhpp-compression-layers-the-shock-front-and-the-material-boundary); appended on 24 December 2026, DECISIONS item 40): the second normal, the number of columns in its fit, the second normal speed, the second obliquity, `compression_jump` and `second_reading` (`off` when the recorder's tracker has no second fit, else `ok` or the reason why a number is missing; `none` in a row of the material boundary, whose other six are `NaN` and `0`). The revision token is unchanged because every earlier column keeps its name, place and value and readers address columns by name. `compression_jump` is the compression of an ideal jump and not a measurement of the plasma behind the front.
- `tracks/limits.tsv` (`amhd-limits-1`) has one row per side and stencil of a sample whose side states exist. Header: `revision ordinal t_s track_id column side stencil first_cell last_cell rho_kg_m3 p_Pa v_r_m_s v_theta_m_s v_phi_m_s B_r_T B_theta_T B_phi_T uncertainty`. For the front, `side` is `upstream` or `downstream` and `stencil` is `quiet` (the quiet-cell fit) or `far` (the independent fit); `uncertainty` is the relative difference of the two fits of that side. For the material boundary, `side` is `inside` or `outside`, `stencil` is `quiet`, and `uncertainty` is `NaN`. The state is the eight primitive components at the tracked radius.

The tables judge nothing, and no row of item 30 judges them. The archive package stores, hashes and checks them as tables only; it has no content rules for them (`archive/README.md`, "Deferred"). With tracking switched off (`SeriesRunInfo::track` false) both tables hold their header only, every cell is smooth ambient and valid, and only the axis and fallback flags and flag bit 5 of the shock-front switch are set. The cap path always tracks.

**The source identity of a build** (item 31, reading w). A rule of the library's makefile runs at every call of make and writes `<build>/generated/amps_mhd/source_identity.hpp` when its content changes (until DECISIONS item 59 the CMake build did the same with `cmake/AmhdSourceIdentity.cmake`). It holds four constants:

| Constant | Root key, manifest key | Meaning |
|---|---|---|
| `kSourceTreeDigest` | `code_tree_digest`, `source_tree_digest` | SHA-256 of the text made of one line `<SHA-256 of the file>  <path>` (two blanks) for every file below the library root whose name does not end in `.md`, with paths relative to the root, in ascending bytewise order. Markdown is left out; tests and build files count |
| `kSourceFileCount` | `source_files` | Number of files in that list |
| `kSourceRevision` | `code_revision`, `source_revision` | `git rev-parse HEAD` of the checkout, followed by `+dirty` when git reports any difference below the library root (an untracked file included); `unknown` when git or the checkout is not available |
| `kCompilerIdentity` | `compiler` | Compiler identity and version, C++17, build type and flags |

A file that cannot be hashed stops the build.

### 12.11 The independent references of stage B

Item 30 names four references, each built and checked before the solver it judges (item 20, term 2). They include and link nothing of the solver; they share only the reference package's error type and, for R3, its planar jump roots. They hold the data of the solar verification problems and exist only with `AMHD_SOLAR=1`. Their own tests are in the group `reference`; the production ladder of R1 is in `reference-ladder`.

| Reference | Directory, library | What it is | Oracle of |
|---|---|---|---|
| R1 | `reference/radial`, `amhd_reference_radial`; program `amhd-radial-pulse` | Spherically symmetric gas dynamics with point-mass gravity and prescribed heating: primitive variables in non-conservative form, uniformly spaced points, fourth-order finite differences, classical fourth-order Runge–Kutta with a fixed step, no limiter and no added dissipation. `amhd-radial-pulse` computes the response of the wind or of the static control to the small pulse and writes it as a self-describing text file | The pulse rows on both equilibria, `boundary.outer_extension`, and its own qualification rows `pulse.reference_qualified.*` |
| R2 | `reference/solar`, `amhd_reference_solar` (`cap_driver.hpp`) | Closed forms of the driver (window, time profile, inflow state), of its angular and time moments, of the flux densities of the prescribed inflow state and of their integrals through r = r0. Next to the edges of the window and of the pulse, where the closed form cancels, a Gauss-Legendre evaluation replaces it | The driver and driven-boundary rows `cap.driver.*`, `cap.boundary.*` |
| R4 | `reference/solar`, `amhd_reference_solar` (`wind_profiles.hpp`) | Closed forms of the wind, the static atmosphere, the heating, the potential and the pulse, with their ring-cell and face integrals | The input rows, and the quiet-state row that needs an external reference (`quiet.pulse.injected_energy`) |
| R3 | `reference/manufactured`, `amhd_reference_manufactured` | A manufactured field (definition 10 of item 30) with an analytic front and contact, smeared along the normal; the downstream states come from the qualified planar jump roots. **It is not a solution of the equations of motion** | The tracker rows `track.*` |

Each directory has its own `README.md` with the construction, the qualification and the limits of validity.

### 12.12 Verification: the group `solar`

The sixth group, `solar`, follows the protocol of [Section 7](#7-verification-system): an inventory, a begin fixture, row-writing tests and a receipt. It exists only in a build with `AMHD_SOLAR=1` (its entries in the test table carry `only solar=1`). The inventory `tests/expected/solar.txt` holds 159 named rows, every one expected PASS and none entered as a limitation, and 16 diagnostic prefixes. The run of record was made with 134 rows and 9 prefixes; the other 25 rows and 7 prefixes belong to DECISIONS items 40 and 44, whose work is not finished: the eight `track.r2.*` rows have a test, the tests `solar.wall-512x128` and `solar.wall-1024x256` write the six `wall.*` rows, and the scorer of the campaign writes the eleven `cap.*.r2` rows. The six `wall.*` rows took the place of six rows `incline.*` on 25 December 2026. Those belonged to the plane shock of item 40, part D; all six failed in the development run of that day (DECISIONS item 42), and the owner decided that the test is replaced (item 43) and approved the replacement (item 44). In the development runs of 25 and 26 December 2026 all six rows `wall.*` fail (STATUS, "Second reading of the front"), so the receipt of the group would read FAIL on this source. It was written with the 106 rows and 6 prefixes of item 30 on 20 December 2026. It was extended twice on 22 December 2026: right after the owner approved item 35 and before any code of the shock-front switch, by the 17 rows and the prefix `cap.switch.` of item 35; and after the owner approved item 38, before any code of the finer comparison was in the source tree, by the 11 rows `cap.finer.*` and the prefixes `cap.angle.` and `cap.order.`. It was extended a third time on 24 December 2026, after the owner approved item 40 and before any code of the second reading existed, by 25 rows (`track.r2.*`, `incline.*`, `cap.u16.*.r2`, `cap.finer.*.r2`) and the prefixes `track.r2.first.`, `incline.first.`, `incline.order.` and `cap.r2.`. The earlier rows are unchanged in it each time. On 25 December 2026, after the owner approved item 44 and before any code of its test existed, the six rows `incline.*` and the prefixes `incline.first.` and `incline.order.` were taken out, and the six rows `wall.*` and the prefixes `wall.first.`, `wall.order.`, `wall.missing.`, `wall.upstream.` and `wall.start.` were entered; the other 153 rows and 11 prefixes are unchanged (SHA-256 `d3ba6fce9a6a6c42d7d4957ecb40902ad852fb115e215f2454a0f20e2128d319`). As in every group, the receipt fails on any missing, blocked, unsuccessful, stale or rebuilt row.

**Families of the inventory** (item 30, "Expected rows"; item 35, "Rows added to the group `solar`"):

| Family | Rows | Test program |
|---|---|---|
| Reference | `pulse.reference_qualified.wind`, `.hydrostatic` | `tests/test_solar_pulse.cpp` |
| Inputs | `wind.constants`, `wind.initial.*`, `wind.potential_moments`, `wind.heating.cell_integrals`, `hydrostatic.initial.cell_integrals` | `tests/test_solar_inputs.cpp` |
| Boundaries | `boundary.*` (7) | `tests/test_solar_boundary.cpp`; `boundary.outer_extension` in `tests/test_solar_pulse.cpp` |
| Quiet state | `quiet.*` (17) | `tests/test_solar_quiet.cpp`; `quiet.pulse.injected_energy` and `quiet.fault.perturbed_reference` in `tests/test_solar_pulse.cpp` |
| Steady state and pulse | `wind.plain.order`, `hydrostatic.plain.order`, `pulse.wind.*`, `pulse.hydrostatic.*` | `tests/test_solar_pulse.cpp` |
| Material | `material.*` (4) | `tests/test_solar_material.cpp` |
| Cap inputs | `cap.deck.*`, `cap.driver.*`, `cap.boundary.*` (9) | `tests/test_solar_cap_inputs.cpp` |
| Columns | `columns.*` (5) | `tests/test_solar_columns.cpp`; `columns.uniform_null.shock` in `tests/test_solar_campaign.cpp` |
| Cap invariants | `cap.zero_drive.*` (3, `cap.zero_drive.no_switch` of item 35 among them), `cap.ledger`, `cap.ct_drift`, `cap.heating.integral`, `cap.tag.bounds`, `cap.restart.bitwise`, `cap.ordering`, `cap.sector35.ledger`, `cap.sheath.moving_volume`, `cap.outflow.no_incoming`, `cap.front.odd_even` (item 35) | `cap.restart.bitwise` in `tests/test_solar_restart.cpp`; the other twelve in `tests/test_solar_campaign.cpp` |
| Shock-front switch | `switch.*` (15, item 35) | `tests/test_solar_switch.cpp` |
| Tracker | `track.*` (14) | `tests/test_solar_tracker.cpp` |
| Second reading of the front, known answers (item 40, part C) | `track.r2.normal`, `.speed`, `.compression`, `.obliquity` and `track.r2.inclined.*` (8) | `tests/test_solar_tracker.cpp`, families `second` and `inclined`. In the development run of 24 December 2026 with the far upstream fit of item 41 all eight pass; the closest is `track.r2.inclined.compression`, 0.00864 against 0.01. With the quiet-cell fit, before item 41, that row (0.193) and `track.r2.inclined.obliquity` (1.589° against 1°) failed on the layer smeared over 3 cells (STATUS, "Second reading of the front") |
| Second reading of the front, plane shock (item 44, in place of item 40, part D) | `wall.512x128.*`, `wall.1024x256.*` (6) | `tests/test_solar_wall.cpp`, built as `amhd-test-solar-wall`; the tests `solar.wall-512x128` and `solar.wall-1024x256`. One uniform gas moves toward the reflecting equatorial plane at twice its sound speed, and a plane shock of Mach 3 leaves the plane. The shock starts at once at the plane, which item 19 counts as a start from a jump; the owner set that condition aside for this test alone (item 44). In the development run of 25 December 2026 the three rows of 512×128 fail: a ripple of the solver behind the front gives the tracker second layers, it refuses every scored sample as `folded`, and the rows say nothing about the second reading. The six rows `incline.*` of the earlier test (`tests/test_solar_incline.cpp`, still built, no longer registered) failed in the development run of 25 December 2026 and are not in the inventory (DECISIONS item 42; STATUS, "Second reading of the front") |
| Second reading of the front, campaign (item 40, part B) | `cap.u16.*.r2` (7), `cap.finer.*.r2` (4) | `tests/test_solar_campaign.cpp`. No result on the run matrix yet |
| §16 | `cap.u16.*` (12) | `tests/test_solar_campaign.cpp` |
| Archive | `archive.solver.*`, `archive.fault.rejected_state` (6) | `tests/test_solar_archive.cpp` |
| Scope | `scope.solar_disabled`, `scope.run_labels`, `scope.shock_layer_off` | `tests/test_solar_scope.cpp` |

Diagnostic prefixes without a vote: `pulse.difference.` (the two modes of the pulse against each other), `cap.pilot.` (the timing pilot, `tests/test_solar_pilot.cpp`), `cap.control.` (the paired two-wave and first-order controls, and since item 35 the two controls without the shock-front switch), `cap.lateral.` (coupled minus columns), `cap.layer.` (the sheath inventories with a band next to the contact left out), `cap.unresolved.` (outputs not scored, with the reason), `cap.switch.` (where the shock-front switch acted, and the odd–even measure of every driven case; item 35), `cap.angle.` (two mesh comparisons angle by angle; item 38) and `cap.order.` (the observed order of convergence over three meshes; item 38).

**The rows of the shock-front switch** (item 35, approved by the owner on 22 December 2026; fixtures in item 31, reading ab). Seventeen rows, every one expected PASS and none entered as a limitation. Their formal results are in `STATUS.md`. The fifteen rows `switch.*` are written by `amhd-test-solar-switch` (`tests/test_solar_switch.cpp`); the two rows `cap.*` by the scorer of the campaign. Unless a row says otherwise, the fixtures of `switch.*` use γ = 5/3, μ0 of the library, the HLLD pair, second order with the MC limiter and the Courant number 0.35. The rows `switch.*` need no campaign, and none of them is a predecessor of it: the stop rule is that of item 30.

| Row | What it measures | Gate |
|---|---|---|
| `switch.sensor.definition` | The cells whose mark in the operator sample differs from the test's own evaluation of the formula of [Section 12.3.1](#1231-the-shock-front-switch), formed from the solver's recovered primitives and the areas and volumes of the mesh. Fields constant in each cell with their steps on cell faces: pressure steps of several strengths and directions with converging flow, a contact, a diverging step and a step without flow, values just below and just above ε, and a corner; on a slab and on a spherical mesh. At least one cell must be marked in the fields that must mark and none in those that must not | 0 cells (exact) |
| `switch.sensor.columns` | The same in column mode, against the formula without its polar terms; and for every field that does not depend on the polar coordinate, the full and the column solver mark the same cells | 0 cells (exact) |
| `switch.sensor.quiet_wind` | Cells marked in the operator sample of the start state of the quiet wind: the card with `drive=none` and the switch at ε = 5 on 256×64, 512×128 and 1,024×256, full and column transport | 0 cells (exact) |
| `switch.face.two_wave` | With the test hook, at every radial and conical face, interior and next to every boundary kind: a switched face carries the five fluxes and the toroidal induction flux of the two-wave solver for its face states, every other face those of the configured solver, and no face of a kind that is never switched is switched | 0 bits (exact) |
| `switch.edge.two_wave` | An edge that touches a switched face carries the voltage of the two-wave stencil, every other edge the voltage of its own stencil. Judged as DECISIONS item 36 says: at first order every edge is compared, with the two-wave run where it touches a switched face and with the run without the switch elsewhere; at second order the edges that touch a switched face are compared with the two-wave run and the edges none of whose eight stencil faces is switched with the run without the switch. The number is the count of edges that differ. The comparison must be able to fail at each order | 0 edges (exact, bit for bit) |
| `switch.off.identity` | 200 accepted steps of the card on 64×16 with `drive=localized`, once with `shock_switch=none` and once with `pressure-jump-1` and the threshold 10³⁰⁰, which nothing reaches: every array of the state, the clock, the ledger and the counters. The run with the switch must mark no cell | 0 bits (exact) |
| `switch.quiet.preserved` | The quiet wind with subtraction and every cell in the test list, 100 accepted steps on 64×16 and 256×64, full and column transport. Judged as DECISIONS item 36 says: the elements of the state arrays whose value differs from the start state, a zero of either sign being zero, plus the elements whose bits differ from the same run without the switch after the same 100 steps (the clock counts as one element). The count of switched faces must equal the faces that can be switched times the evaluations, so that the row cannot pass without a switched face | 0 elements (exact) |
| `switch.planar.symmetry` | The planar shock of definition 2 below without its perturbed cells, with and without the field, to 0.4 s: every row of the state arrays and of the marks of the final operator sample equals the first row. At least one cell must be marked | 0 bits (exact) |
| `switch.quirk.hydro` | The odd–even entropy difference of definition 2 with the switch, no field | 0.05 (the criterion of the Athena++ test) |
| `switch.quirk.parallel` | The same with the field along the shock normal | 0.05 (the same) |
| `switch.quirk.ledger` | The largest ledger residual over its scale in the run of `switch.quirk.parallel` at 0.4 s; a line whose scale is zero must have a residual of exactly zero | 1e-10 (as `cap.ledger`) |
| `switch.quirk.ct_drift` | The largest drift of the flux sum of a cell in that run (`max_flux_drift`) | 1e-12 (as `cap.ct_drift`) |
| `switch.restart.bitwise` | That run restarted at half time, 0.2 s, against the uninterrupted run: the restart bytes of the two final states. The record must have the layout `AMHDRST4` and switch counters that are not zero | 0 bits (exact) |
| `switch.fault.off` | The fault row of definition 3 below | passes when the defect is seen (item 30, definition 12) |
| `switch.configuration` | Wrong outcomes among the cases listed below: the two keys resolve as stated, a deck without them resolves to `none`, and every refusal of the deck, of the solver and of the restart returns its code | 0 wrong outcomes (exact) |
| `cap.front.odd_even` | The odd–even measure of definition 1 below, largest over the ten voting arms and their outputs. An arm without a voting output at or after 5,400 s fails the row whatever the value | 1e-3 (a choice of item 35, below) |
| `cap.zero_drive.no_switch` | The faces switched over the whole run of the three cases without drive, both arms, summed from the counters `<arm>_shock_faces` of their manifests. A manifest that does not record `shock_switch=pressure-jump-1` makes the row ERROR | 0 faces (exact) |

**Two of these rows are judged by an amended fixture, which the owner accepted on 22 December 2026 (DECISIONS item 36).** As reading ab first wrote their fixtures both rows failed in development (item 31, the entry after reading ab, 22 December 2026, 03:00 CST). Neither failure was a defect found in the switch, and no gate and no library file changed.

- `switch.edge.two_wave`. Reading ab compares every edge that touches no switched face with the solver without the switch. That holds only for an edge none of whose eight stencil faces is switched ([Section 12.3.1](#1231-the-shock-front-switch)). The accepted judgment compares, at first order, every edge with its expected solver, and at second order the edges that touch a switched face with the two-wave solver and the edges with no switched face in their stencil with the solver without the switch. The edges in between are counted and reported with their largest difference; they are compared with nothing, because none of the three runs holds their reference. That is what the amendment gives up.
- `switch.quiet.preserved`. Reading ab requires the start bits of every array. The quiet wind keeps every value, but the zeros of the conical flux change their sign from minus to plus in the first step, with or without the switch; the row `quiet.wind.preserved` records the same and is judged on numbers. The accepted judgment counts the elements whose value differs from the start, a zero of either sign being zero, and the elements whose bits differ from the same run without the switch. The row no longer states that the start bits are kept; the elements whose zero changed sign are reported.

The program keeps the numbers as reading ab first had them as records of the two rows, marked as having no vote (`number_as_reading_ab_first_had_it_no_vote`).

*The gate of `cap.front.odd_even`* is a choice of item 35: an alternation of relative amplitude A moves a sample taken from one column by A; the smallest gate of §16 is 1% (the front radius), and 1e-3 keeps the alternation at one tenth of it.

**Definition 1, the odd–even measure**, as `MeasureOddEven` in `tests/test_solar_campaign.cpp` implements it. It is formed for one arm from the archive records `p` and `rho` of every cut alone, without the tracker. i is the radial row, counted from 0 at the base, and j the column.

1. In every column j the ratio p(i, j)/p(i+1, j) is formed for i = 0 to Nr − 2. s(j) is the row of the largest ratio (the first such row). The column takes part when that ratio is at least 2.
2. The band: with the localized drive the columns whose centre angle, the mean of their two face angles, lies below 20°, inside the core of the drive; with the uniform drive every column.
3. For a column j of the band, the five columns j − 2 to j + 2 are taken, with mirror columns beyond the axis and beyond the equator (column −1 is column 0, −2 is 1, Nθ is Nθ − 1 and Nθ + 1 is Nθ − 2). All five must take part, and m is the smallest s over them. The cells (i, j) with max(0, s(j) − 10) ≤ i ≤ m − 2 take part: where s(j) − 10 is below the first row, the cells from the first row on take part.
4. d(i, j) = [ρ(i, j−2) − 4 ρ(i, j−1) + 6 ρ(i, j) − 4 ρ(i, j+1) + ρ(i, j+2)] / (16 ρ(i, j)), dimensionless. For a pure alternation of relative amplitude A it is A; for a smooth profile it is of fourth order in the column width.
5. The measure of a cut is the root mean square of d over the n cells that take part, √(Σ d² / n). A cut votes when n is at least 16.
6. The value of an arm is the largest measure over its voting cuts. The row reads the coupled arm (`full`) of ten voting cases: the seven localized cases on full transport (`localized-coarse`, `localized-mid`, `localized-phase`, `localized-fine`, `localized-fine-halfcfl`, `localized-fine-cadence`, `localized-fine-extended`) and the three uniform ones (`uniform-coarse`, `uniform-mid`, `uniform-fine`). Its value is the largest over the ten arms. It is met when that value is at most 1e-3 and every one of the ten arms has a voting cut at or after 5,400 s.

**Definition 2, the odd–even test of the slab** (Quirk 1994; T. Hanawa, H. Mikami and T. Matsumoto 2008, J. Comput. Phys. 227, 7952, section 3.2; the numbers of the Athena++ problem `quirk`).

- A slab of 128×16 cells on 0 ≤ x ≤ 1 m and −1/16 m ≤ y ≤ 1/16 m; γ = 5/3; `copy` boundaries in x and `periodic` boundaries in y. The faces lie at whole multiples of 1/128 m, which binary64 holds exactly.
- Left of the face x = 51/128 m: ρ = 3.692 kg m⁻³, v_x = −0.625 m s⁻¹, p = 26.85 Pa. Right of it: ρ = 1 kg m⁻³, v_x = −5 m s⁻¹, p = 0.6 Pa. This is a Mach 6 shock that moves at about +1 m s⁻¹.
- In the column of cells just left of that face (index 50, counted from 0), every second row, starting with the first, has ρ = 3.557 kg m⁻³, v_x = −0.406 m s⁻¹, p = 25.54 Pa.
- `hydro`: no field. `parallel`: B_x = √μ0 T everywhere, so that B_x²/(2μ0) = 0.5 Pa; the same jump is then an exact parallel shock.
- The HLLD pair, order 2 with the MC limiter, SSPRK2 and the Courant number 0.35, to 0.4 s, with `pressure-jump-1` at ε = 5.
- The judged number is |p/ρ^γ in cell (50, 1) − p/ρ^γ in cell (50, 0)| at 0.4 s, in these units. At the start it is 0.037.
- The initial data contain a shock jump. They are fixtures of a test program and carry the label of item 19.

**Definition 3, the fault row `switch.fault.off`.** The defect is the missing switch: the run of `switch.quirk.hydro` with `shock_switch=none`. The row passes when the judged number of definition 2 exceeds 0.05 without the switch and stays at or below 0.05 with it, in the same program. Item 35 states the risk before any output: the Athena++ value that motivated the test belongs to another scheme, and if the HLLD pair of this library stays below 0.05 in this test without the switch, the row fails and says that the test does not see the defect here.

**The cases of `switch.configuration`** (reading ab). Deck: the card resolves to `none`; the card with `shock_switch=pressure-jump-1` and `shock_switch_threshold=5` resolves to the switch with the threshold 5; refused with `invalid_input` are the switch without a threshold, a threshold without the switch (also the value 0, and also beside `shock_switch=none`), the thresholds 0, −1, `inf` and `nan` with the switch, the switch with `solver=hll`, and an unknown token of `shock_switch`. Solver: every refusal of [Section 12.4](#124-additions-to-amps_mhdmeridian_solverhpp) with its code; the boundary audit with the switch is accepted on the boundaries of the cap, and a test list with a valid index is accepted. Restart: a record of a run with the switch is refused with `generation_conflict` by a solver without the switch and by one with another threshold; a run without the switch writes `AMHDRST3` and one with it `AMHDRST4`; the four fields of the switch block survive encoding and decoding.

**A row of item 30 whose program changed.** `cap.deck.card` keeps its recorded definition (reading s). Its program checked that the schema has exactly the keys of the card; since item 35 it checks that the schema has the keys of the card and the two keys of the switch and nothing else, and that the card resolves to `shock_switch=none` (reading aa, a correction of the words of item 35, which say that the row stays as it is). Every other check of the row is unchanged.

**Diagnostics of the switch** (no vote; the scorer of the campaign). For every case with a drive, the controls included, under `cap.switch.<case>.` with every `-` of the case name written `_`, from the coupled arm `full`:

- `faces_share`: the counter `full_shock_faces` over `full_face_solves` of the manifest, the share of the Riemann problems of the accepted steps that took the two-wave flux of the switch;
- `odd_even`: the measure of definition 1 for this arm, largest over its voting cuts.

For the cases that state the switch, also, from flag bit 5 of the archive:

- `marked_per_front_column`: the cells with bit 5 within 8 rows of the cell of a valid tracked front (the 8 is a choice of the diagnostic), per such front, over all cuts;
- `front_cell_marked_share`: the share of the valid tracked fronts whose own cell has bit 5;
- `marked_in_mixing_layer`: the most cells with bit 5 and a tag fraction strictly between 0.1 and 0.9 in one cut;
- `mark_difference`, for the uniform drive only: the cells whose bit 5 differs between the arms `full` and `columns`, summed over the cuts.

Under the existing prefix `cap.control.`, `cap.control.noswitch_mid.` compares `noswitch-mid` with `localized-mid` and `cap.control.noswitch_fine.` compares `noswitch-fine` with `localized-fine`, coupled arm with coupled arm, by the seven quantities of the comparisons of §16 (`front_radius`, `contact_radius`, `normal_speed`, `compression`, `obliquity`, `sheath_inventory`, `thickness`), as `cap.control.twowave.` and `cap.control.firstorder.` compare the other two controls with `localized-mid`.

**The rows of the finer comparison** (item 38, approved by the owner on 22 December 2026; item 31, reading ad). Eleven rows, every one expected PASS and none entered as a limitation, written by the scorer of the campaign. "The comparison" is the arm `full` of `localized-fine` (1,024×256) against the arm `full` of `localized-finer` (2,048×512), with the scored sample of definition 7 on these two runs. The rows `cap.u16.*` keep 512×128 against 1,024×256, and `cap.front.odd_even` keeps its ten voting arms.

| Row | What is judged | Gate |
|---|---|---|
| `cap.finer.front_radius`, `cap.finer.contact_radius` | as the rows of the same name under `cap.u16.`, on the comparison: the largest difference over the scored samples at the eight fixed angles, relative to the value on the finer mesh | 1% |
| `cap.finer.normal_speed`, `cap.finer.compression` | the same | 2% |
| `cap.finer.obliquity` | the same, as a difference of angles | 2° |
| `cap.finer.sheath_inventory` | the same for the three inventories, at the fixed angles and in the sector | 3% |
| `cap.finer.thickness` | the same | 5% |
| `cap.finer.separation` | the smallest ratio of the thickness to the combined widths over the scored samples of both runs | above 1 |
| `cap.finer.core_samples` | the smaller of the two numbers of scored samples at 0° and at 15°, counted over the output times both runs have | at least 60 |
| `cap.finer.core` | the largest of the seven differences, each divided by its limit, over the scored samples at 0° and at 15° alone; the sector is left out | 1 |
| `cap.finer.odd_even` | the measure of definition 1 of item 35 on the arm `full` of `localized-finer`, columns below 20°, largest over its voting outputs | 1e-3 |

- *Without scored samples.* When no sample of the comparison is scored at any angle, the first eight rows and `cap.finer.core` are FAIL. `cap.finer.core` is also FAIL when either of the two angles has no scored sample (reading ad takes the stricter reading of item 38). `cap.finer.odd_even` fails without a voting output at or after 5,400 s.
- *The gate of 60 samples* is a choice of item 38: one hour of outputs. The other gates are those of §16 and of `cap.front.odd_even`.
- *What `cap.finer.core` carries.* The seven differences, each the largest over the two angles (`obliquity` in degrees, the others relative), the ratio of each angle (`ratio_angle0`, `ratio_angle15`) and the two numbers of scored samples; its location is the sample of the largest ratio.
- *Why a row for the core.* The eight rows judge every angle together, as §16 asks, and the flank of the front can decide them. Item 37 asks that the cap itself be judged. 0° and 15° lie in the core of the drive, which reaches to 25°.
- *Status.* A missing or incomplete `localized-finer` makes the eleven rows ERROR; a campaign that is held back makes them SKIP. None of them is a predecessor of the campaign.

**Diagnostics of the finer comparison** (no vote).

- `cap.unresolved.finer.angle<A>`: the outputs of the comparison not scored at the fixed angle A, with the first scored time; `cap.unresolved.finer.fine.<reason>` and `cap.unresolved.finer.finer.<reason>`: the samples of each of the two runs that are not scored, by reason.
- `cap.angle.mid_fine.angle<A>` and `cap.angle.fine_finer.angle<A>`: for 512×128 against 1,024×256 and for 1,024×256 against 2,048×512, the largest of the seven differences at the fixed angle A, each over its limit (unit `gate`), with the seven differences, the number of scored samples and the first scored time. The first of the two pairs is written even when the finer run is missing.
- `cap.order.angle<A>.front_radius`, `.normal_speed` and `.compression`: over the output times at which the sample of the angle is scored on `localized-mid`, `localized-fine` and `localized-finer` alike, m₁ is the mean of (value on 512×128 − value on 1,024×256) / value on 1,024×256 and m₂ the mean of (value on 1,024×256 − value on 2,048×512) / value on 2,048×512, both with their signs. The value of the row is log₂(|m₁| / |m₂|); it is an observed order of convergence only where the two means have the same sign (`same_sign` = 1). The row has no value when no such output exists or a mean is zero. It carries m₁ (`mean_mid_fine`), m₂ (`mean_fine_finer`), the number of outputs and their first and last time.
- Under `cap.switch.localized_finer.`: the diagnostics of the switch for the new arm, as for every driven case.

These diagnostics decide nothing. Item 38 declares them before any output on 2,048×512, so that a later decision of the owner on the three failing rows of §16 rests on numbers named in advance.

**Tests of the group.** Every test program writes its rows itself and receives `--group-dir`, `--group` and `--test-name` from its entry in the test table. Its opening comment describes every row it writes and the fixture it uses; DECISIONS item 30 and the readings of item 31 hold the gates and fixtures.

| Test | Program and options | Time limit |
|---|---|---|
| `solar.quiet-preserved`, `-ledger`, `-restart`, `-tags`, `-donor`, `-audit`, `-gravity` | `amhd-test-solar-quiet --only <family>` | 7200 s |
| `solar.inputs` | `amhd-test-solar-inputs` | 3600 s |
| `solar.boundary` | `amhd-test-solar-boundary` | 3600 s |
| `solar.cap-inputs-deck`, `-driver`, `-voltage` | `amhd-test-solar-cap-inputs --only <family>`, with `--proposal` (the card is read from the proposal file) and `--examples` | 3600 s |
| `solar.cap-inputs-boundary` | the same with `--only boundary` | 28800 s |
| `solar.material` | `amhd-test-solar-material` | 3600 s |
| `solar.tracker-accuracy` | `amhd-test-solar-tracker --only accuracy` (no solver runs) | 7200 s |
| `solar.tracker-roots`, `-admission`, `-refused`, `-fault` | `amhd-test-solar-tracker --only <family>` | 3600 s |
| `solar.tracker-second` | `amhd-test-solar-tracker --only second`: the second reading on the fixture of the accuracy rows (no solver runs) | 7200 s |
| `solar.tracker-inclined` | `amhd-test-solar-tracker --only inclined`: the second reading on the inclined manufactured front, three meshes and two widths (no solver runs; about 25 minutes) | 14400 s |
| `solar.wall-512x128`, `solar.wall-1024x256` | `amhd-test-solar-wall --only 512x128` and `--only 1024x256`, each with `--examples`: the plane shock of item 44, one solver run to 11,160 s for each mesh (about 13,700 and 27,400 steps; estimated at 75 minutes and 7.5 hours of one core), archived from 9,420 s on under `<group-dir>/wall/<mesh>` and read back from `tracks/surfaces.tsv`. With `--construction-only 1` the program builds the exact solution, checks the rule of the scored outputs, runs no solver, writes no row and ends with status 3. `--only wiring` is a development run on 128×32 that writes diagnostics alone | 21600 s, 86400 s |
| `solar.wall-order` | `amhd-test-solar-wall --only order`: the diagnostics `wall.order.*` from the rows of the two runs; no solver; after both | 600 s |
| `solar.pulse-reference`, `solar.pulse-energy` | `amhd-test-solar-pulse --only reference`, `--only energy` | 3600 s |
| `solar.pulse-wind-subtracted`, `-wind-plain`, `-hydrostatic-subtracted`, `-hydrostatic-plain` | `amhd-test-solar-pulse --only <family>` | 28800 s |
| `solar.pulse-difference` | `amhd-test-solar-pulse --only difference`; depends on the four run families | 600 s |
| `solar.columns` | `amhd-test-solar-columns` | 3600 s |
| `solar.scope_solar_off_build` | `tests/scope_solar_off_build_make.sh`: builds a second tree with the library's makefile and `AMHD_SOLAR=0`, builds `amhd-run` there and lists its targets and tests (the tests through the runner); writes no row (fixture `amhd_scope_solar_off`) | 3600 s |
| `solar.scope-labels`, `solar.scope-disabled` | `amhd-test-solar-scope --only labels`, `--only disabled`, with `--amhd-run` and `--examples`; `disabled` also needs the second build tree | 1800 s |
| `solar.archive-solver`, `-epochs`, `-fault` | `amhd-test-solar-archive --only <family>`, with `--amhd-run`, `--amhd-inspect` and `--examples` | 3600 s |
| `solar.cap-restart` | `amhd-test-solar-restart --examples` (the row `cap.restart.bitwise`) | 3600 s |
| `solar.cap-pilot` | `amhd-test-solar-pilot --examples`: the timing pilot (diagnostics `cap.pilot.` only). Its entry in the test table has `alone yes`, so no other test runs beside it (item 31, addition to reading z) | 3600 s |
| `solar.cap-campaign-run` | `amhd-test-solar-campaign --run` with the campaign directory, the inventory, `--examples`, `--amhd-run`, `--script tests/run_cap_campaign.sh` and `--cores`: the step that makes the campaign; writes no row | 864000 s |
| `solar.cap-campaign` | `amhd-test-solar-campaign --campaign <dir> --expected tests/expected/solar.txt --amhd-inspect <program>`: scores the campaign runs found in `<dir>` | 14400 s |

The fifteen rows `switch.*` are written by the program `amhd-test-solar-switch` (`tests/test_solar_switch.cpp`), which the test table registers in this group beside the tests above.

The scope and archive tests start the program `amhd-run` as a user runs it and read the files it leaves; the archive tests read the series back through the standalone reader and replay its ledger with `amhd-inspect`. The tracker test runs no solver.

**Running one family.** Run the group with the runner ([Section 7.5](#75-running-the-groups)). The whole group is

```sh
"$job/amps" --build "$PWD/$job/build" --group solar --jobs 4 --output-on-failure
```

and one family, for example the quiet-state ledgers, is

```sh
"$job/amps" --build "$PWD/$job/build" --test solar.quiet-ledger
```

The receipt of such a partial run fails by design, because the other rows are missing. The rows of the selected test are in `results/solar/current/rows/`. Several families take hours of serial time: the four pulse runs and `solar.cap-inputs-boundary` have time limits of 28,800 s each. The whole group's receipt cannot pass until the cap campaign has been run and scored. A run of the whole group starts the campaign when the stop rule and the budget rule allow it (below).

**Supporting checks outside the receipt.**

- `analysis.region_map` (label `analysis`, program `amhd-test-region-map`, `tests/test_region_map.cpp`): a counted-check program for `ClassifyRegions` and `MarkShockSwitch`, with every expectation written by hand from the rules of `region_map.hpp` on tracked cuts built in the test; the tracker does not run. Its checks `switch.*`, which are checks of this program and not rows of the group, cover bit 5: the cells of marked interior and edge faces, no bit when nothing is marked or an array is empty, the rest of the map unchanged, and the four refusals with an unchanged map. It prints one line per check and a summary, and writes no row.
- `analysis.cap_metrics` (label `analysis`, program `amhd-test-cap-metrics`, `tests/test_cap_metrics.cpp`): a counted-check program for the measures of [Section 12.8.4](#1284-amps_mhdanalysiscap_metricshpp-measures-of-a-driven-cap), with every expectation derived from the rules of the header by an engineer who did not write the module. It writes no rows and takes no part in a receipt.
- `run2d.*` (label `run2d`, [Section 11.11.9](#11119-tests)): the checks of the two-dimensional run path. One check expects what `amhd-run` does with the token `solar-cap-1`, which depends on whether the solar packs are built.
- The reference tests of R1 to R4 (labels `reference` and `reference-ladder`) and the archive tests (label `archive`), among them `archive.replay_ledger` for `--replay-ledger`.

**Stop and report before the cap campaign** (item 30, the two additions and the timing pilot). The campaign is every run of the run matrix, eighteen cases (item 31, reading y; item 35, "The campaign"; item 38; `tests/support/cap_campaign_matrix.hpp`): the drives `none`, `uniform` and `localized` on 256×64, 512×128 and 1,024×256, each as a comparison run (`transport=full` and `transport=columns` in lockstep); four variants of the localized drive with one arm, `transport=full` (the 769×193 mesh, and on 1,024×256 half the Courant number, an output every 30 s, and an outer radius extended to at least 60 solar radii); the two controls on 512×128 with the localized drive, the two-wave face solver (`twowave-mid`) and first-order reconstruction (`firstorder-mid`), as comparison runs; and the two controls of the shock-front switch, `noswitch-mid` on 512×128 and `noswitch-fine` on 1,024×256, with the localized drive, one arm (`transport=full`), the HLLD pair and `shock_switch=none`; and the case of item 38, `localized-finer`, which is the deck of `localized-fine` with `nr=2048` and `ntheta=512` and one arm (`transport=full`). Every second face of the 2,048×512 mesh is a face of the 1,024×256 mesh. The deck of every case states the key `shock_switch`, appended to the card. Every case that uses the HLLD pair states `shock_switch=pressure-jump-1` with `shock_switch_threshold=5`, the first-order control included, so that it differs from its base in the reconstruction alone, except the two `noswitch-*` cases, which are the configuration of the first formal run (job `amhd-stage-b.npw2OynC`). `twowave-mid` states `shock_switch=none`: with the two-wave solver everywhere there is nothing to switch to, and the deck refuses the switch.

- Before it, the timing pilot runs 200 accepted steps on 1,024×256 with the drive on and one output, and reports steps per simulated hour, cell steps per second, peak resident memory and bytes per cut (prefix `cap.pilot.`). The runner runs the pilot alone, whatever `--jobs` is given, so that the rate it measures is not shared with another test. The campaign starts without a further question only when the projected serial time of the whole matrix is at most 100 core-hours and its output at most 200 GiB; otherwise the implementer reports and waits.
- Its predecessors are `pulse.reference_qualified.wind`; the five input rows `wind.*`; every `boundary.*` row; every `quiet.*` row; `pulse.wind.response.subtracted` and `pulse.wind.response.plain`; every `cap.deck.*`, `cap.driver.*` and `cap.boundary.*` row; `columns.suppression`, `columns.lockstep`, `columns.uniform_null.smooth` and `columns.fault.polar_source_kept`; and every `track.*` row. If a predecessor is FAIL, ERROR or SKIP, the campaign is not run, the implementer reports and waits, and the rows that need the campaign are SKIP with the predecessor named, never PASS and never FAIL.
- The order rows of the steady state and of the pulse, the static-control rows and the material rows are not predecessors; a failure there is reported as FAIL and does not stop the campaign. Item 30 also lists every `quiet.*` row; the second addition to reading y (for the owner's review) takes that list as written, so the two rows `quiet.hydrostatic.preserved.*` are predecessors, and a predecessor without a row stops the campaign rows as well.

**How the campaign is made and scored.** The last three tests of the group make the pilot, make the campaign and score it. Their opening comments are their full description; readings y and z of item 31 record what they measure. The campaign is written to `<build>/results/solar/campaign`, which the test table names. The processors on which it runs its cases are the table variable `campaign_cores` (default `0`), given as `--set campaign_cores=<list>` to the runner ([Section 7.10](#710-the-test-table-and-the-runner)). Until DECISIONS item 59 the two were the CMake cache variables `AMHD_CAP_CAMPAIGN_DIR` and `AMHD_CAP_CAMPAIGN_CORES`, with the same defaults.

- `solar.cap-pilot` (`tests/test_solar_pilot.cpp`) makes the timing pilot of item 30 in the test program itself, through the deck layer with the solver and the series recorder that `amhd-run` uses, because `amhd-run` has no option that stops after a number of steps. It times the configuration of record, so its deck states `shock_switch=pressure-jump-1` with the threshold 5 (reading aa). It writes the measured numbers and the projected cost of the seventeen cases (reading z; the two control cases of item 35 included) as diagnostics `cap.pilot.`, with no vote, whether or not the predecessors pass. The two projection rows `cap.pilot.projected_core_hours` and `cap.pilot.projected_GiB` carry `within_budget` (1 or 0). With the options `--mesh` or `--steps`, which exist to exercise the program quickly, every row says that it is not the pilot of item 30.
- `solar.cap-campaign-run` runs `amhd-test-solar-campaign --run`, the step that makes the campaign. It reads the rows the group has written so far and applies two rules in this order. The **stop rule**: every predecessor named in the frozen inventory must have a PASS row; a predecessor without a row holds the campaign back as well. The **budget rule**: both projection rows of the pilot must exist, must come from the pilot of item 30 and not from a run with `--mesh` or `--steps`, and must carry `within_budget` = 1. When a rule holds the campaign back, the step prints the first row that holds it back and the reason, runs nothing, writes no row and ends with exit status 0, so the runner counts the test as passed. Otherwise it writes the decks of the eighteen cases and their list `cases.tsv` into `<campaign>/decks` (unless a list is already there) and starts `tests/run_cap_campaign.sh`, which runs `amhd-run` once for every case into `<campaign>/<case>`, one serial case at a time on each processor of `AMHD_CAP_CAMPAIGN_CORES`. The list starts with `localized-finer`, the longest case, and has the other cases in the order of the matrix after it (reading ad). The script gives each processor the lines of the list that fall to it in turn, so the processor of the first line also runs the lines one processor count further on; with seven processors these are `localized-coarse` and `twowave-mid`. The order changes no row, because every case is a serial run of its own. The output of the script goes to `<campaign>/campaign-run.log`. The step ends with status 0 when the script ends with 0, and with 1 otherwise. Its time limit is 864,000 s (ten days).
- `solar.cap-campaign` runs `amhd-test-solar-campaign` without `--run`: the scorer. It runs no solver and reads the archives in the campaign directory through the standalone reader and `amhd-inspect` only. Its first act is the same two rules. When a rule holds the campaign back, it writes all 47 voting rows as SKIP, each naming the first row that holds the campaign back, reads nothing, and ends with exit status 1, so the runner counts the test as failed. Otherwise a case that a row needs and that was not run, did not complete, or left an archive the reader refuses makes that row ERROR, as do a table that cannot be parsed and an inspection tool that cannot be run. A criterion evaluated and not met is FAIL, and a comparison row without a single scored sample is FAIL (definition 7). The scorer ends with status 1 when any row is not PASS.
  - *The eleven rows of the second reading* (names ending in `.r2`; DECISIONS item 40, part B, and item 31, reading ae) have a third rule, applied after the other two. Their predecessors are the eight rows `track.r2.*` and the rows `wall.*` of the meshes concerned (item 44; until 25 December 2026 the rows `incline.*`): both meshes for `cap.u16.*.r2`, 1,024×256 alone for `cap.finer.*.r2`. A predecessor without a PASS row makes them SKIP, each naming it. These known-answer rows are not predecessors of the other 36 rows.
  - *How they are judged.* A row takes the samples that its first-reading row scores, with the gate of that row. The normal speed, the compression and the obliquity of the front come from the columns `normal_speed2_m_s`, `compression_jump` and `obliquity2_rad` of `tracks/surfaces.tsv`, brought to the fixed angle by the same stencil. A scored sample without the second reading on either run of a comparison is missing, and one missing sample makes every `.r2` row of that comparison FAIL. An archive without the seven columns, or one written with another half-angle, makes the rows ERROR.
  - *Diagnostics without a vote,* under `cap.r2.`: the second reading by pair and angle, the fitted compression over the ideal jump by mesh and angle, and the first-order extrapolation of the fitted compression from the two finest meshes over the ideal jump of 2,048×512.
- Both campaign tests are ordered after every other test of the group, and the scorer after the step that makes the campaign.

**When a rule holds the campaign back**, the step that makes it passes, the scorer fails, the 47 rows are SKIP with the first holding row named, and the receipt of the group fails. That is the intended outcome of item 30: the implementer reports and waits. When the rules allow it, a run of the whole group **starts the campaign**, which takes many core-hours and writes its archives below `AMHD_CAP_CAMPAIGN_DIR`.

**By hand.** `amhd-test-solar-campaign --write-decks <deck-dir> --examples <examples>` writes the decks and `cases.tsv` and writes no row. `tests/run_cap_campaign.sh <amhd-run> <deck-dir> <campaign-dir> [<cores>]` then runs the cases. The script judges nothing and **does not check either rule**: whoever starts it by hand has to know that every predecessor has a PASS row and that the pilot is inside its budget. It leaves a case directory that holds a complete run alone, so it can be started again after an interruption, and stops before starting anything if a case directory is in any other state; it never deletes or overwrites.

**The development matrix** (second addition to reading y). Each of the three modes of `amhd-test-solar-campaign` accepts `--matrix development --stop-s T`, with T a multiple of 60 s: the same eighteen cases on 64×16, 128×32, 256×64 and 193×49, with 512×128 for the level of item 38, run to T. It exists to exercise the programs before the campaign. With the development matrix, and only with it, `--sizes LEVEL=NRxNTHETA[,LEVEL=NRxNTHETA...]` replaces the mesh of the levels named, `LEVEL` being `coarse`, `mid`, `fine`, `phase` or `finer` (reading ad): it allows the scorer to be rehearsed on archives that already exist, and it writes the deck of a single level on its formal mesh with a short stop time. With it, the step that makes the campaign does not apply the two rules, and the scorer reports them without applying them. Every row the scorer writes then says that it comes from the development matrix and is not a row of record; such rows are never part of a formal run. The tests of the test table do not use the development matrix.

**The formal run of stage B.** The script `tests/run_stage_b.sh` is run from the AMPS root, for example on a list of processors with `taskset`:

```sh
AMHD_CAMPAIGN_CORES=<a>,<b>,... taskset -c <list> sh src/models/axisymmetric_mhd/tests/run_stage_b.sh
```

`AMHD_CAMPAIGN_CORES` (default `0`) lists the processors on which the campaign runs its cases and must lie inside the affinity of the script; `AMHD_JOBS` (default 2) is the number of tests the runner runs at a time; the script gives `AMHD_CAMPAIGN_CORES` to the runner as `--set campaign_cores=<list>`. The script creates a new job directory below `test_output/axisymmetric_mhd/`, named `amhd-stage-b.` with a random suffix, for every invocation and overwrites nothing. It compiles the runner into the job directory and builds with the library's makefile and `AMHD_SOLAR=1`, then runs, on the same build, the groups `reference`, `reference-ladder`, `archive` and `general`, the supporting groups `analysis` and `run2d` (counted for information, outside every receipt), the stage A group `meridian` (so that stage A is repeated on the stage B source), and last the group `solar`, which holds the campaign. It records the source revision, the hash of every library file that is not Markdown, the hashes of the two inventories and of `DECISIONS.md`, the digests of the runner and of the test table, the compiler, make, the processor affinity, the build log, the runner's log and the receipt of every group, the wall time of each test, and the row counts by status. Every group runs even if an earlier one fails; exit codes are recorded, not interpreted. Its `review.log` records the first SKIP row of the scorer, if there is one, as the reason the campaign was held back (a SKIP row of the second reading, `cap.*.r2`, is recorded there too, although the campaign ran; DECISIONS item 60), and the case list of the campaign with the exit status and wall time of each case, or that the campaign was not run. When the campaign is held back, the receipt of `solar` fails; the header of the script calls that the intended outcome, not an error of the script. The script does not check that the gates and the inventory are approved; it records the hash of the inventory it ran against. It does not run the part-1 groups `bounded`, `planar-release` and `qualification` or the sanitizer build (`tests/run_review.sh` does). A complete campaign under this script takes many core-hours and needs disk space under the job directory; the header of the script gives an estimate, and the pilot's projection is in `STATUS.md`.

**Results.** `STATUS.md`, section "Part 2, stage B", records which rows pass, fail or have no result in development, and which open decision of the owner a failing row waits for. None of it is a row of record. A change of any gate, row or fixture needs a versioned decision; a failing row is reported as FAIL and analysed, and the gate is not touched.

### 12.13 Files and targets added by stage B

| Path | Contents | Target | Built |
|---|---|---|---|
| `include/amps_mhd/meridian_solver.hpp`, `src/meridian_solver.cpp` | The stage B additions of [Section 12.3](#123-what-the-solver-does-differently-in-stage-b) | `amhd_solver` | always |
| `include/amps_mhd/meridian_audit.hpp`, `src/meridian_audit.cpp` | The boundary audit | `amhd_solver` | always |
| `include/amps_mhd/meridian_series.hpp`, `src/meridian_series.cpp` | The series recorder | `amhd_meridian_series` | always |
| `analysis/include/amps_mhd/analysis/ideal_jump.hpp`, `meridian_tracker.hpp`, `region_map.hpp` | The analysis of [Section 12.8](#128-the-analysis-headers) | `amhd_analysis` | always |
| `analysis/include/amps_mhd/analysis/cap_metrics.hpp`, `analysis/cap_metrics.cpp` | Measures of a driven cap ([Section 12.8.4](#1284-amps_mhdanalysiscap_metricshpp-measures-of-a-driven-cap)) | `amhd_analysis` | always |
| `problems/solar/include/amps_mhd/problems/solar.hpp`, `problems/solar/solar.cpp` | The solar packs | `amhd_problems_solar` | `AMHD_SOLAR=1` |
| `problems/solar/include/amps_mhd/problems/solar_deck.hpp`, `problems/solar/solar_deck.cpp` | The deck `solar-cap-1` | `amhd_solar_deck` | `AMHD_SOLAR=1` |
| `apps/run_solar.cpp` | The cap path of `amhd-run` | `amhd-run` | `AMHD_SOLAR=1` |
| `makefile` (the rule of `generated/amps_mhd/source_identity.hpp`) | The source identity of a build (until DECISIONS item 59: `cmake/AmhdSourceIdentity.cmake`) | – | always |
| `reference/radial/`, `reference/solar/`, `reference/manufactured/` | R1, R2 and R4, R3 | `amhd_reference_radial`, `amhd_reference_solar`, `amhd_reference_manufactured` | `AMHD_SOLAR=1` |
| `examples/solar-cap-1.in` | The card of Appendix B1 | – | – |
| `tests/test_solar_*.cpp`, `tests/scope_solar_off_build_make.sh`, `tests/expected/solar.txt` | The group `solar` | `amhd-test-solar-*` | `AMHD_SOLAR=1` |
| `tests/test_solar_switch.cpp` | The fifteen rows `switch.*` of the shock-front switch (DECISIONS item 35; fixtures of item 31, reading ab) | `amhd-test-solar-switch` | `AMHD_SOLAR=1` |
| `tests/test_solar_incline.cpp` | The plane shock of DECISIONS item 40, part D (item 31, reading af). Its six rows `incline.*` failed in the development run of 25 December 2026 and left the inventory by item 44. Built so that the recorded result can be repeated by hand; not registered as a test | `amhd-test-solar-incline` | `AMHD_SOLAR=1` |
| `tests/test_solar_wall.cpp` | The six rows `wall.*` of the plane shock that leaves the reflecting equatorial plane, and the diagnostics `wall.first.`, `wall.missing.`, `wall.upstream.`, `wall.start.` and `wall.order.` (DECISIONS item 44; item 31, reading ag) | `amhd-test-solar-wall` | `AMHD_SOLAR=1` |
| `tests/test_region_map.cpp` | The region-map checks | `amhd-test-region-map` | always |
| `tests/test_cap_metrics.cpp` | The checks of the measures of a driven cap (test `analysis.cap_metrics`) | `amhd-test-cap-metrics` | always |
| `tests/support/cap_campaign_matrix.hpp` | The run matrix of eighteen cases, the order in which they are started and the development matrix, with the keys of the shock-front switch that each case states, shared by the pilot and the campaign program (header only) | – | – |
| `tests/run_cap_campaign.sh` | Runs `amhd-run` for every case of the campaign; checks neither rule. Started by `solar.cap-campaign-run` | – | – |
| `tests/run_stage_b.sh` | The formal run of stage B | – | – |

The ledger replay of `amhd-inspect` (`archive/apps/replay_ledger.hpp`, `replay_ledger.cpp`) belongs to the archive package and is described in `archive/README.md`. To link the solar packs from another program inside this build, use `amhd_problems_solar` (and `amhd_solar_deck` for the deck layer) beside the targets of [Section 11.8](#118-worked-example); include directory `problems/solar/include/`.

### 12.14 Not implemented in stage B

- A passing receipt of the group `solar`. The cap campaign has been run under the stop rule and the budget rule in the formal runs, and its 25 scored rows of that time (the twelve cap invariant rows other than `cap.restart.bitwise`, `cap.zero_drive.no_switch` and `cap.front.odd_even` of item 35 among them, `columns.uniform_null.shock` and the twelve `cap.u16.*` rows) are rows of record, as are the eleven rows `cap.finer.*` of item 38 since the formal run of 22 to 23 December 2026; `STATUS.md` holds them, and the five that fail.
- A passing result of all eleven rows `cap.finer.*` of item 38. In the formal run of 22 to 23 December 2026 nine pass, and `cap.finer.normal_speed` and `cap.finer.compression` fail at 45°; `STATUS.md` has the rows.
- A cure of the slow convergence on the flank of the shock. The shock-front switch does not address it (item 35, "What this item does not address"), and neither does the finer comparison (item 38, "What this item does not address"); between 512×128, 1,024×256 and 2,048×512 the compression at 40° and 45° converges more slowly than first order. A read-only study (DECISIONS item 39; `STATUS.md`, "Flank study") places the difference in the layer of about 15 cells behind the captured front, inside which the stencils of [Section 12.8.2](#1282-amps_mhdanalysismeridian_trackerhpp-compression-layers-the-shock-front-and-the-material-boundary) read; nothing has been changed on account of it. The seventeen rows of the switch have formal results in `STATUS.md`.
- The MinMod limiter in the neighbours of a marked cell, which Mignone et al. (2012) pair with the two-wave flux; item 35 takes the flux alone ([Section 12.3.1](#1231-the-shock-front-switch)).
- The boundary audit together with the switch on a mesh with an `exterior`, `copy` or `periodic` boundary: it is refused, because the audit does not rebuild a switched boundary face.
- The flux correction `shock-layer` in two dimensions: it stays off and is not extended (item 20, term 5; item 35).
- A revision of the part-1 expectation that `solar-cap-1` is refused, which item 30 says is revised once the pack is enabled: `tests/run_review.sh` still checks that an incomplete `solar-cap-1` deck is refused with exit 2. The formal script `tests/run_stage_b.sh` ([Section 12.12](#1212-verification-the-group-solar)) runs the part-1 group `general` and the stage A group `meridian` again on the stage B source (item 30, "What stage B changes in existing checks"); `STATUS.md` holds its formal runs.
- Resuming a comparison run with `amhd-run`: the restart payload holds one arm ([Section 12.9.6](#1296-checkpoints-and-resuming)).
- The line export and the differentiable sampler of Appendix C4 (item 30, choice f: they stay with their consumer, work package P9, which is not authorized).
- A row that judges the region codes, the validity mask, the flags or the surface tables. The diagnostics under `cap.switch.` read flag bit 5 without a vote.
- Everything in the list "Not in stage B" of [Section 12.1](#121-status-and-scope): rotation, a lower corona, heat conduction and radiative loss, design A beyond DP1a, parallel execution, the SEP reader and particles, and event use.
