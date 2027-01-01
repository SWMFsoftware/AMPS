# AMPS ideal-MHD library (`src/models/axisymmetric_mhd`)

This is a reusable ideal-MHD finite-volume library for AMPS, with the namespace `AMPS::MHD`. It implements **part 1** and, as experimental code, stage A and (in progress) stage B of **part 2** of the owner-approved plan in [`AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md`](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md) (draft 3.1, SHA-256 `f61e8633…b19b88b`). Part 1 is the **planar pack**:

- independent oracles;
- the minimal core types;
- the planar fluid update;
- the §9.2 sudden-start piston and the §9.3 smoothly driven piston;
- the §10 frozen planar benchmark;
- the §7 planar HLLD degeneracy exercise.

**Part 2** was granted by the owner in two stages (DECISIONS item 20). **Stage A, the generic part, meets its gate with six accepted limitations: the receipt of its formal run of 20 December 2026 reads PASS WITH 6 ACCEPTED LIMITATIONS (72 PASS, 6 FAIL of 78 rows). That is not a clean pass, and the code keeps the label EXPERIMENTAL.** It consists of:

- spherical-meridian finite volumes with constrained transport (`amps_mhd/meridian_mesh.hpp`, `meridian_induction.hpp`, `meridian_solver.hpp`), restart (`meridian_restart.hpp`). Since 29 December 2026 the source of the solver is organized as pieces, a driver and a transport, with unchanged results (`amps_mhd/meridian_window.hpp`, `src/meridian_transport.hpp`; MANUAL §11.5; DECISIONS item 69), and the mesh can be cut in radius and in angle into pieces (`amps_mhd/meridian_layout.hpp`; DECISIONS items 72 and 76). Since 30 December 2026 the pieces can live in several MPI processes (`amps_mhd/process_group.hpp`; built only with `AMHD_MPI=1`; EXPERIMENTAL, development evidence only; MANUAL §11.5 and §11.11.11; DECISIONS item 80);
- the non-solar packs `axial_wave` and `magnetic_ring` (`problems/meridian/`);
- the portable archive `amhd-series-1` (`archive/`);
- the two-dimensional path of `amhd-run` with stop and resume (`apps/run_meridian.cpp`; restart payload in `amps_mhd/meridian_output.hpp`; MANUAL §11.11). Several of its rules are proposals that await the owner (DECISIONS item 28);
- two independent references: a quadrature oracle for the geometry (`reference/geometry/`) and a cylindrical calculation of the magnetic ring (`reference/cylindrical/`).

The mesh and the staggered fluxes have been measured against their oracle. The owner approved the stage A gates on 20 December 2026 (DECISIONS item 21), and the tests of the two-dimensional update were first run that day. The first formal run was made that day (job `test_output/axisymmetric_mhd/amhd-stage-a.pc6z8c7c`): 71 of the 77 rows passed and 6 failed, with no ERROR and no SKIP, so its receipt was FAIL. The failures are the order of accuracy on the coarsest mesh pair (five rows) and the angular-momentum row of the torsional wave. No gate was changed. The owner then accepted the six rows as limitations of stage A (DECISIONS item 29): they stay FAIL on record, a scored row for polar regularity was added, and every piston run of `amhd-run` is labelled until a ramp threshold is set. The second formal run, on that source (job `test_output/axisymmetric_mhd/amhd-stage-a.3M5o3TCj`), reads PASS WITH 6 ACCEPTED LIMITATIONS: 72 of the 78 rows pass and 6 fail, with no ERROR and no SKIP, and every row of the first run is reproduced. Part 1 was run again formally on the same source and reproduces every earlier row. Three production changes followed the first runs and are accepted by the owner (DECISIONS items 25 to 27: the ledger scale, the drift measure, the face lever arms of the toroidal components); `STATUS.md` gives every result. See MANUAL chapter 11 and `STATUS.md`.

**Stage B of part 2, the solar part, is EXPERIMENTAL and not qualified.** Its current formal run, on 22 to 23 December 2026, has 129 PASS and 5 FAIL of 134 rows, and its receipt reads FAIL (STATUS, "Third formal stage B run"). It adds a comparison with a finer mesh to the formal run of 22 December 2026, which has 120 PASS and 3 FAIL of 123 rows (STATUS, "Second formal stage B run"). Both were made with the shock-front switch, a switch to two-wave fluxes at the faces of strong-shock cells. The owner approved the switch on 22 December 2026 (DECISIONS item 35) as the cure of a column-to-column instability of the shock front, which the first formal run of 21 December 2026 had shown with the HLLD pair on the finest mesh (103 PASS, 3 FAIL of 106 rows; STATUS, "First formal stage B run"). The switch is off unless a deck states it. All 17 of its rows pass, two of the unit rows by a fixture the owner amended (DECISIONS item 36), and the odd–even measure of the front reads 8.2e-5 against its gate of 1e-3. The three failing rows of the run of 22 December 2026 are the ones that failed before: comparisons of the shock between meshes, in which the normal speed and the compression exceed their gates on the flank of the front (2.8% and 5.1% against 2%). The owner decided on 22 December 2026 that they stay FAIL and open until a comparison on a finer pair of meshes is in (DECISIONS item 37). The owner approved the design of that comparison on 22 December 2026 (DECISIONS item 38): one more case of the campaign, on 2,048×512, eleven rows `cap.finer.*` and two families of diagnostics. In the current formal run nine of the eleven pass and two fail. Inside the core of the drive, at 0°, 15° and 25°, the meshes 1,024×256 and 2,048×512 agree within every gate. On the flank of the front, at 45°, the compression differs by 3.0% and the normal speed by 5.6%, against 2%, and the compression converges there more slowly than first order. The three rows that failed before fail again, with the same values. The owner decided on 23 December 2026 that the five rows stay FAIL for now (DECISIONS item 39). A read-only study of the flank followed: the compression that the front's own motion implies agrees between the two finest meshes to 0.4%, and what differs is the solution within about 15 cells behind the captured front, where the tracker reads the state (STATUS, "Flank study"). How the five rows are recorded is open for the owner. On 24 December 2026 the owner approved a second reading of the front's normal and compression (DECISIONS item 40). Its known-answer check on a manufactured field gave 6 PASS and 2 FAIL of 8 rows in a development build, and the work stopped there as the approved order says. The owner then decided that the second reading takes the tracker's far upstream fit (DECISIONS item 41); run again, the check gives 8 PASS of 8 (STATUS, "Second reading of the front"). The next step of item 40, a plane shock run by the solver from a jump, was run in a development build on 25 December 2026 by the owner's decision (DECISIONS item 42). **All six of its rows fail:** the shock that the solver forms from that jump is stronger than the exact one (over the scored outputs the pressure behind it is 4% to 29% high), so the front runs up to 5.5% ahead of the exact front. The tracker reads the computed front where it is; the rows therefore say nothing about the second reading. The work stopped there as the approved order says, and what is done with that test is open for the owner (STATUS, "Second reading of the front"). The owner decided on 25 December 2026 that this test is replaced (DECISIONS item 43) and approved the design of the replacement the same day (DECISIONS item 44): a plane shock that leaves the reflecting equatorial plane, with six rows `wall.*` in the inventory in place of the six rows `incline.*`. Its test is written (`tests/test_solar_wall.cpp`). **Its development runs on 512×128 and 1,024×256 gave 6 FAIL of 6 rows on 25 and 26 December 2026:** the computed front lies within about one cell of the exact one, but a ripple of the solver behind it gives the tracker second layers, and the tracker refused every scored sample on both meshes. The ripple is as strong on the finer mesh, so a finer mesh would not help. The rows therefore say nothing about the second reading. The work stopped there as the approved order says, and what is done with this test is open for the owner (STATUS, "Second reading of the front"). **No formal run was made from the source tree as it stands: its inventory names 159 rows, and the eleven campaign rows of the second reading are SKIP unless the six rows `wall.*` pass.** Do not use it for science. The owner approved its gates, its definitions and its 106 expected rows on 20 December 2026 (DECISIONS item 30), and the row inventory `tests/expected/solar.txt` was frozen before any stage B code existed. The code listed below has been written since. The group `solar` holds a test program for each of the 134 rows of the run of record (the 106 of item 30, the 17 of item 35 and the 11 of item 38) and for the 25 rows of item 40 (the eight known-answer rows of the tracker, the six rows of the plane shock, which since 25 December 2026 are the rows `wall.*` of item 44, and the eleven campaign rows of the second reading, which the scorer writes); its last three tests make the timing pilot, make the cap campaign (the run matrix of item 30, eighteen cases since item 38) and score it. The receipt of the group passes only when every row of the inventory passes. Stage B is built only with `AMHD_SOLAR=1` (the default), except its generic parts. It consists of:

- the solar packs (`problems/solar/`, `amps_mhd/problems/solar.hpp`): the verification wind under point-mass gravity with prescribed heating, the static control, and the driven cap with its passive tag; and the deck layer of the profile `solar-cap-1` (`amps_mhd/problems/solar_deck.hpp`, example `examples/solar-cap-1.in`);
- solver additions (`amps_mhd/meridian_solver.hpp`, `meridian_audit.hpp`): gravity through the stored energy, heating, a quiet reference subtracted at the faces, inflow, outflow and mirror-equator boundaries, matched radial columns advanced in lockstep, an effective and a raw conservation ledger, the ledger of a fixed 35° sector, and an independent audit of the boundary transfers;
- shock and contact tracking, the region map and the measures of a driven cap (`analysis/include/amps_mhd/analysis/ideal_jump.hpp`, `meridian_tracker.hpp`, `region_map.hpp`, `cap_metrics.hpp`);
- the cap path of `amhd-run` (`apps/run_solar.cpp`), with `--compare-columns`, checkpoints, and stop and resume of one arm. It writes the series archive `amhd-series-1` of every arm from the solver (`amps_mhd/meridian_series.hpp`), which `amhd-inspect --verify-all` and `--replay-ledger` read;
- four independent references, R1 to R4 (`reference/radial/`, `reference/solar/`, `reference/manufactured/`);
- the group `solar` (`tests/test_solar_*.cpp`), the campaign script `tests/run_cap_campaign.sh` and the formal script `tests/run_stage_b.sh`.

The code has no rotation, runs offline, is not linked into AMPS and uses no event data. It is serial as built by default and in every formal run; a build with `AMHD_MPI=1` runs the two-dimensional solver and `amhd-run` on several processes, for development only. The wind and the cap are verification inputs chosen to admit a known solution; they are not a model of an event. See MANUAL chapter 12, DECISIONS items 30 to 33, and `STATUS.md` for the current development results.

| Document | Content |
|---|---|
| [STATUS.md](STATUS.md) | Current capability label, every gate result, open items. **Read first.** |
| [REPAIR_INVESTIGATION.md](REPAIR_INVESTIGATION.md) | The §10 start-up defect: mechanism, repair candidates tested, and the evidence for technical review |
| [DECISIONS.md](DECISIONS.md) | Owner decisions (Appendix F rows 01–15), reviewed digest and implementation choices awaiting review |
| [MANUAL.md](MANUAL.md) | Build, physics, API reference, `amhd-run` decks, verification system, extension rules; chapter 11: the experimental stage A code of part 2; chapter 12: the experimental stage B code (solar packs, cap run, tracking, series archive) |
| [archive/README.md](archive/README.md) | The portable archive `amhd-series-1` (stage A) and `amhd-inspect`, with the ledger replay `--replay-ledger` |
| [reference/README.md](reference/README.md) | The independent reference solutions (Rankine–Hugoniot oracle, exact gas Riemann solver, Lagrangian piston code, front locator) |
| [SEP_SHOCK_LINK_PROPOSAL_v4.md](SEP_SHOCK_LINK_PROPOSAL_v4.md) | **A design, revised after two external reviews, not implemented:** how the SEP particle model runs the solver inside its own simulation, step by step beside the particles, reads the shock front from a table that grows during the run, and continues with its own drag law from 20 R☉ (DECISIONS items 65, 86, 88 and 89). |
| Drafts 2.0 and 3.0 of the same proposal | **Not in the repository:** these two drafts, their external reviews and the answers to the reviews. Draft 4.0 can be read without them, and its Section 14 says what changed from draft 3.0 (DECISIONS items 87 to 89). |
| [SEP_SHOCK_LINK_PROPOSAL_v1.md](SEP_SHOCK_LINK_PROPOSAL_v1.md) | **The first draft, replaced and kept unchanged:** how the SEP particle model could run the solver at its start, read the shock from a sealed history and hand over to a ballistic shock at 20 R☉ (DECISIONS item 46). |
| [PARALLELIZATION_PROPOSAL_v1.md](PARALLELIZATION_PROPOSAL_v1.md) | **A design, accepted by the owner, and built up to step MP4:** how the two-dimensional solver runs on several MPI processes, with one writer for every shared face and edge and fields that do not depend on the layout; a plan for OpenMP; and the measured cost of the serial solver (DECISIONS items 64 to 66). Its step MP1, a restructuring of the solver's source with unchanged results, is done (items 67 to 69), and so are steps MP2a and MP2b, a mesh in several pieces in one process, cut in radius and in angle (items 71 to 76), step MP3, the pieces in several processes (items 79 and 80), and step MP4, permanent tests of it (items 82 to 85 and 90). The goal is to advance the solver inside the SEP simulation. Formal runs are serial. |
| [PARALLEL_TEST_PROPOSAL_v1.md](PARALLEL_TEST_PROPOSAL_v1.md) | **A list, approved by the owner:** the rows, gates and cases of permanent tests of the solver on several pieces and processes, step MP4 of the parallelization proposal (DECISIONS items 82 to 85). All rows pass (item 90). MANUAL §7.13 describes the programs, and STATUS gives the results. |
| [NIGHTLY_TEST_PROPOSAL_v1.md](NIGHTLY_TEST_PROPOSAL_v1.md) | **A proposal, decided in part:** how the library's stand-alone tests could run every night in the AMPS nightly routine, as a test application built with `Config.pl` and make (DECISIONS items 48 to 60). Four of its steps are done: the library's `makefile`; the test table `tests/test_table.txt` with the runner `test/srcAxisymmetricMHD/main.cpp`; the test application `test/axisymmetric-mhd` itself, with its input file `input/test/axisymmetric-mhd.input` and its `makefile`; and the retirement of CMake (step N6, on the owner's order ahead of steps N4 and N5). The nightly routine does not build or run the application yet. |
| [DESIGN_A_CORONAL_SHOCK_PROPOSAL_v5_1.md](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v5_1.md) | **Design A, not implemented:** an axisymmetric CME-shock calculation from 1.05 to 30 R☉ (DECISIONS items 23 and 24). The owner accepted its recommendations on 20 December 2026; it follows stage B and nothing of it is authorized yet. Draft 5.1 records those decisions and adds a base at 1.012 R☉ to the base-height sensitivity test. Drafts [5.0](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v5.md) (the answer to the fourth review), [4.0](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md), [3.0](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md) and [2.0](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md) are kept unchanged |
| [DESIGN_A_CORONAL_SHOCK_REVIEW_v1.md](DESIGN_A_CORONAL_SHOCK_REVIEW_v1.md), [DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v1.md](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v1.md) | The first technical review of design A (of draft 1.0, [kept unchanged](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md)) and the implementer's point-by-point response |
| [DESIGN_A_CORONAL_SHOCK_REVIEW_v2.md](DESIGN_A_CORONAL_SHOCK_REVIEW_v2.md), [DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v2.md](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v2.md) | The second technical review of design A (of draft 2.0) and the implementer's point-by-point response |
| [DESIGN_A_CORONAL_SHOCK_REVIEW_v3.md](DESIGN_A_CORONAL_SHOCK_REVIEW_v3.md), [DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v3.md](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v3.md) | The third technical review of design A (of draft 3.0) and the implementer's point-by-point response |
| [DESIGN_A_CORONAL_SHOCK_REVIEW_v4.md](DESIGN_A_CORONAL_SHOCK_REVIEW_v4.md), [DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v4.md](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v4.md) | The fourth technical review of design A (of draft 4.0) and the implementer's point-by-point response |

## What the code does

- **Face kernel** (`include/amps_mhd/riemann.hpp`, `include/amps_mhd/face_solver.hpp`, `src/riemann.cpp`, `src/face_solver.cpp`, `src/solvers/`):
  - The Riemann solver is **not hard-wired**. Each solver is an object implementing `FaceSolver`, selected by pointer or by registered name (`FaceSolverRegistry`). The front end `SolveFace` validates the request, reduces it to a stationary face, calls the solver, checks the answer and applies the moving-face transform. A new solver is one class plus one registration; the column, `amhd-run` (`solver=`), the `<solver><order>` test schemes and the generic contract test (`tests/test_solver_registry.cpp`) need no change. See MANUAL §4.3.5.
  - Built-in solvers: `hll` (HLL with Davis bounds) and `hlld` (HLLD after Miyoshi & Kusano 2005, the default), in a local (n, t1, t2) frame.
  - Faces may translate. The kernel returns the inertial flux `F − wU` through the moving face, using the Galilean transform of proposal A3.
  - Near-coincident HLLD denominators are classified against 64ε. HLLD→HLL fallbacks are reported by reason and never applied silently.
  - An impermeable moving wall has exactly zero mass flux and a work rate `w (p_w − B_n²/2μ0)`.
- **Planar column** (`include/amps_mhd/planar_column.hpp`, `src/planar_column.cpp`):
  - Finite volumes storing cell integrals per unit area. A uniform normal field is shared by all faces. The grid can translate rigidly.
  - MC-limited primitive reconstruction and SSP-RK2 (or forward Euler for the historical comparison).
  - A cellwise §7 timestep with a stage recheck.
  - Atomic rejection with up to eight halvings, and no floors anywhere.
  - Exact landing on output knots.
  - A compensated per-component conservation ledger with separate left and right boundary receipts.
- **Stage-flux corrections** (`include/amps_mhd/flux_correction.hpp`, `src/flux_correction.cpp`, `src/corrections/`):
  - An optional plug-in, selected by pointer or by registered name, that may change the face fluxes of a grid line before the conservative difference. **The default is none**, and the scheme is then unchanged bit for bit.
  - Built-in: `shock-layer`, which puts the fluxes inside a captured fast-shock layer on the jump-condition line (the §10 repair attempt; DECISIONS items 17–19). It is opt-in and **experimental**: its result rows (`hlld2+shock-layer.*`) are in the `qualification` group and carry no release vote.
- **Planar pack** (`problems/planar/`): exact cut-cell step initialization, the piston problems with exact wall kinematics, and an explicit problem allowlist.
- **Analysis** (`analysis/`): the frozen §10 score, the §9.2 wall-heating diagnostic, the conservative overlap remap used for §9.3, and the characteristic projection of local defects (§10 diagnosis). All of it reads results only.
- **Independent references** (`reference/`): separate code that never includes a solver header. The Lagrangian piston reference is verified analytically against the sudden-start solution (`tests/verify_lagrangian_sudden.sh`, §9.3 item 1) before its smooth solution is used.
- **Applications** (`apps/`):
  - `amhd-run` runs a strict key=value deck (Appendix B1) with no-overwrite outputs and SHA-256 provenance. Its manifest records whether the initial data contain a shock jump (`true`, `false`, or `unclassified` for a piston with a ramp), with the labels of DECISIONS items 19 and 29 (MANUAL §6.4). A second, experimental path runs the stage A problems (MANUAL §11.11). With `AMHD_SOLAR=1` a third, experimental path runs the cap `solar-cap-1` of stage B (MANUAL §12.9).
  - `amhd-receipt` provides the group setup, the receipt check and the unit-test wrapper.
- **Verification** (`tests/`, the test table `tests/test_table.txt`): four test groups, `planar-release`, `bounded`, `qualification` and `general`. Each has a fresh run token and a final receipt that compares the rows of *this* run with an independent inventory in `tests/expected/`. Part 2 adds the groups `meridian` (stage A) and `solar` (stage B, only with `AMHD_SOLAR=1`). Two experimental groups compare the solver on several pieces of the mesh (`parallel`) and on several processes (`parallel-mpi`, only with `AMHD_MPI=1`) with the solver in one piece; they have no vote in stage A or B and are in no tier of the nightly routine (MANUAL §7.13).
- **Qualified scope** (owner decision, DECISIONS item 19): smoothly driven shocks and contacts. A shock started from a jump in the initial data is outside it; the two frozen step-start local rows stay FAIL on record as accepted limitations (MANUAL §1.3).

## Quick start

The complete part-1 review, which is the E2 contract adapted to part 1, runs from the AMPS root:

```bash
sh src/models/axisymmetric_mhd/tests/run_review.sh     # new job dir under test_output/axisymmetric_mhd/
```

It performs these steps:

1. Builds the library with its own makefile, and compiles the runner of the test application, in a fresh `test_output/axisymmetric_mhd/amhd-review.XXXXXXXX` directory.
2. Runs the four groups with the runner, `planar-release` before `qualification`.
3. Runs `amhd-run` on the three example decks, runs the fast-shock deck again with `flux_correction=none`, and checks that a part-2 deck is refused.
4. Repeats the deep rows of `hlld2` and of the experimental `hlld2+shock-layer` on the same binary for reproducibility.
5. Builds and tests a no-sun configuration and a sanitizer configuration.

It records the compiler, make, revision, code digest and the digests of the runner and the test table in `review.log`. The equivalent manual steps:

```bash
m=src/models/axisymmetric_mhd
mkdir -p test_output/axisymmetric_mhd
job=$(mktemp -d test_output/axisymmetric_mhd/my-job.XXXXXXXX)
make -f "$m/makefile" AMHD_BUILD="$PWD/$job/build" -j 2
c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -o "$job/amps" test/srcAxisymmetricMHD/main.cpp
"$job/amps" --build "$PWD/$job/build" --group general        --output-on-failure
"$job/amps" --build "$PWD/$job/build" --group bounded        --output-on-failure
"$job/amps" --build "$PWD/$job/build" --group planar-release --output-on-failure   # about an hour or more
"$job/amps" --build "$PWD/$job/build" --group qualification  --output-on-failure   # after planar-release: matrix, experimental method
```

Result rows and artifacts are written to `<build>/results/<group>/current/`, and each group's verdict is in `receipt.txt` there. An earlier run of the same build is archived as `run-<token>`, never overwritten. The runner's records (a log per test, a table of the tests, a summary) are in `<build>/runner/`. `AMHD_SOLAR=0` builds without the solar part; `AMHD_BUILD_TYPE=Debug AMHD_SANITIZE=1` gives the sanitizer build. Each variant needs its own build directory.

**The build and the runner.**

- The makefile builds; it runs no test. `make -f src/models/axisymmetric_mhd/makefile help` lists its goals and variables, and MANUAL §2 describes them.
- The runner `test/srcAxisymmetricMHD/main.cpp` runs the tests of the test table `tests/test_table.txt`. `--list` shows the tests of a build, `--group` and `--test` select, `--jobs` runs tests side by side. Each test is one serial program, except those of the group `parallel-mpi`, which count as many places as they have processes. MANUAL §7.10 describes the table and the runner.
- The tests can also be built the AMPS way, as the test application `test/axisymmetric-mhd`: `./Config.pl -application=test/axisymmetric-mhd -spice-path=nospice -spice-kernels=nospice`, then `make amps`, then `./amps --group general` (the runner then uses `build/main/axisymmetric_mhd`). Configuring replaces the application that a checkout is configured for, so use a checkout or a copy kept for tests. MANUAL §7.11 describes the application.
- The AMPS nightly routine gets two parts, both in the family `model-axisymmetric-mhd` (step N4; DECISIONS items 61 and 62). The Table test `test/axisymmetric-mhd` in `MakefileTest/Table` builds this application, runs the group `bounded` and checks its receipt. It is also the worked example of compiling, running and checking the library as a Table test. The entry `model-axisymmetric-mhd` in `utility/nightly/runners.json` builds the application and runs `test/srcAxisymmetricMHD/nightly.sh`. That script makes the builds without the solar part and with the sanitizers, then runs two tiers of the test table:
  - `nightly`: the nine groups other than `solar` and `bounded`, then 35 short solar tests, 174 tests in all;
  - `nightly-sanitizer`: `general` and `bounded` on the sanitizer build.

  The runner writes one row per test, and one FAILED row for each of the 12 rows that the inventories record as FAIL. Both parts take effect only after a push. MANUAL §7.12 describes the Table test, the tiers and the rows.
- CMake is not used. Until 28 December 2026 the library also had a CMake build, and the runs of record up to that day were made with it and CTest. It was retired on the owner's order (DECISIONS items 56 and 59) after the three formal scripts, in their make form, reproduced the runs of record: the same verdicts, and the same rows except those that measure the speed or the memory of a run and those newer than the record (DECISIONS item 60; development evidence). Its files can be read in commit `a048540`.

**Stage A of part 2 (experimental).** The group `meridian` runs with `--group meridian`; its longest test, the torsional wave, takes about 80 minutes. The formal stage A run, with its provenance record, is started from the AMPS root on two cores:

```bash
taskset -c 30,31 sh src/models/axisymmetric_mhd/tests/run_stage_a.sh   # new job dir test_output/axisymmetric_mhd/amhd-stage-a.XXXXXXXX
```

It builds the library and runs the groups `reference`, `reference-ladder`, `archive`, `general` and `meridian` with their receipts (MANUAL §11.10). It also runs the checks of the two-dimensional run path (group `run2d`) as a supporting step; they are outside every receipt group.

**Stage B of part 2 (experimental).** The formal stage B run is started from the AMPS root, with the processors on which the cap campaign may run its cases:

```bash
AMHD_CAMPAIGN_CORES=<a>,<b>,... taskset -c <list> sh src/models/axisymmetric_mhd/tests/run_stage_b.sh   # new job dir under test_output/axisymmetric_mhd/
```

It builds with `AMHD_SOLAR=1` and runs, on one build, the groups `reference`, `reference-ladder`, `archive` and `general`, the supporting groups `analysis` and `run2d`, the stage A group `meridian` (stage A repeated on the stage B source) and last the group `solar`. It records the source revision, the hashes of the code, the inventories and `DECISIONS.md`, the logs, the receipts and the row counts in `review.log` of the new job directory. `AMHD_CAMPAIGN_CORES` (default `0`) must lie inside the affinity given to `taskset`; `AMHD_JOBS` (default 2) is the number of tests run at a time; the script gives the processors to the runner as `--set campaign_cores=<list>`. A whole run takes about one day on seven cores and leaves about 150 GB in the job directory, most of it the campaign. The current formal stage B run is that of 22 to 23 December 2026 (`STATUS.md`).

The group `solar` ends with three tests: the timing pilot, the step that makes the cap campaign, and the scorer. The runner runs the pilot alone. The step starts the campaign only when every predecessor of the stop rule of DECISIONS item 30 has a PASS row and the pilot projects a cost inside the budget of item 30. Otherwise it runs nothing, the scorer writes the 47 campaign rows as SKIP with the first holding row named, and the receipt of `solar` fails: that is the intended outcome, and the implementer reports and waits. The group runs with `--group solar`; when both rules allow it, that run starts the campaign, which takes many core-hours. Several tests of the group have time limits of 28,800 s. MANUAL §12.12 describes the rules, the scripts and the development matrix, which exercises the programs on small meshes and writes no row of record.

A single cap run, from the library root with the program of such a build:

```bash
<build>/amhd-run --input examples/solar-cap-1.in --output cap                        # one arm
<build>/amhd-run --input examples/solar-cap-1.in --output cap-pair --compare-columns # coupled cap beside matched columns
```

The deck, the output files, the checkpoints, the series archive and how to check it with `amhd-inspect` are described in MANUAL §12.9 and §12.10.

**Expected outcome under the current status** (details in [STATUS.md](STATUS.md)):

- `planar-release` reads **`RECEIPT PASS WITH 2 ACCEPTED LIMITATIONS`**. The §10 deep local rows of BDAY-PMHD01 and PMHD02 fail the frozen 0.015 gate and stay FAIL on record (DECISIONS item 19). This is not a clean pass. The runner itself reports no failed test, because the two rows are named as expected failures.
- `qualification` passes. Its inventory records the two bounded convergence-ratio rows of the experimental `hlld2+shock-layer` as FAIL, next to the two required historical failures.
- `general` and `bounded` pass.
- `meridian` (stage A) reads **`RECEIPT PASS WITH 6 ACCEPTED LIMITATIONS`**: 72 of its 78 named rows pass, and the six accepted limitations stay FAIL on record (DECISIONS item 29). This is not a clean pass. The runner itself reports no failed test, because the six rows are named as expected failures.
- `solar` (stage B, only with `AMHD_SOLAR=1`) reads **`RECEIPT FAIL`**. In the current formal run, of 22 to 23 December 2026, 5 of its 134 rows fail. On the current source the six rows `wall.*` fail as well, and the eleven rows of the second reading are SKIP because of them (`STATUS.md`).

## Using the library from another AMPS application

Link the targets `amhd_solver` for the face kernel and column, `amhd_problems` for the planar pack, `amhd_analysis` for scoring, and `amhd_common` for the configuration parser, SHA-256 and result rows. All public headers are under `include/amps_mhd/`, plus `problems/planar/include/` and `analysis/include/`. They compile as standard C++17 and contain no AMPS globals, MPI, PIC or SWMF dependencies. The one header that names MPI is `mpi/include/amps_mhd/mpi_process_group.hpp`, of the optional library `amhd_mpi`. The experimental part-2 targets are listed in MANUAL §11.8 (stage A) and §12.13 (stage B: `amhd_problems_solar`, `amhd_solar_deck`, `amhd_meridian_series`).

Under the current grant the library is **not** installed, exported or linked into any AMPS application. Such use requires a separate owner decision (proposal §3.5, Appendix F rows 01 and 11).

## Relation to the AMPS build

The library is in `src/models/axisymmetric_mhd/` since 26 December 2026; it was in `src/axisymmetric_mhd/` before (DECISIONS item 45). The proposal, the Design A documents, the records of earlier runs and seven comments in the non-Markdown files of `reference/` still name the old place: they are frozen or are records, and are not edited. Thirteen relative links in the four Design A review documents no longer resolve: from the new place ten need one more `../`, and the three into `src/models/` drop `models/` from their path. Test output stays under `test_output/axisymmetric_mhd/`.

The stock AMPS build is unchanged:

- The AMPS `Makefile` compiles only explicitly listed source directories.
- `ampsConfig.pl` copies `src/*` (including this directory) into the build tree and rewrites two placeholder tokens in every copied file. No file here contains them, and the test `general.no_amps_placeholders` enforces this.
- The library's own `makefile` is called by the AMPS build in one case only: when the test application `test/axisymmetric-mhd` is configured, the application's makefile runs it (DECISIONS items 54 and 55). Nothing in the AMPS `Makefile`, `Config.pl` or `ampsConfig.pl` refers to it, and no other application builds the library. Building the library into a particle application is proposed, not done (DECISIONS item 47).
- Five files outside the library belong to it: in `test/srcAxisymmetricMHD/` the runner of the stand-alone tests `main.cpp`, the application's `makefile`, `main_lib.cpp` and the nightly script `nightly.sh`, and the input file `input/test/axisymmetric-mhd.input` (DECISIONS items 50, 52, 54 and 61). They are new files. No existing AMPS file was changed for them, except four files of the nightly routine in step N4: a block in `MakefileTest/Table`, an entry in `utility/nightly/runners.json`, a family in `utility/nightly/families.json` and a paragraph in `utility/nightly/README.md`.

## Rules for contributors

The repository `AGENTS.md` files apply. Highlights:

- Physics and units are commented at every block. Use SI internally.
- No fast-math. No floors or silent clipping. Every refusal returns an explicit error.
- Expected states come only from `reference/`, and a solver routine never checks itself.
- Never relax a frozen threshold. The §10 stop rule governs failures (see [STATUS.md](STATUS.md)).
- No test overwrites an earlier result. Every mandatory row is listed in an inventory under `tests/expected/`.
- Do not commit without the owner's approval.
