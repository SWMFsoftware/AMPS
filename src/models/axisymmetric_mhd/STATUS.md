# STATUS — AMPS ideal-MHD library: part 1 (planar pack) and part 2, stage A (receipt PASS WITH 6 ACCEPTED LIMITATIONS), and stage B (formal run with the shock-front switch and a finer mesh: 129 PASS, 5 FAIL of 134 rows; receipt FAIL; 1,024×256 and 2,048×512 agree within every gate inside the core of the drive, and compression and normal speed differ by more than their gates on the flank of the front)

*Last updated: 31 December 2026. Unless marked otherwise, the part-1 numbers below come from the formal review job `test_output/axisymmetric_mhd/amhd-review.kAueQdZq/` (see [Provenance](#provenance)). It is the fifth formal part-1 job; it ran on the source that contains stage A and the changes of DECISIONS item 29. **A sixth formal part-1 job, `amhd-review.ENNQAC3i` (21 December 2026, 23:24 CST, to 22 December, 00:06 CST), ran on the present source, which also contains stage B: all 510 rows of the three builds of the fifth job (321, 86 and 103) are reproduced with identical status, value, gate and location, and there is no other row.** The four earlier formal jobs, `amhd-review.1Y49iRIw`, `amhd-review.YrvHQs0S`, `amhd-review.wem0CIe6` and `amhd-review.Q7wTbphR`, are kept; all 321 rows of the fourth are reproduced here with identical status, value and location, and there is no other row.*

## Where the work stands (31 December 2026)

- **The second external review of the link proposal is answered, and draft 4.0 is written (31 December 2026)** (`SEP_SHOCK_LINK_PROPOSAL_v4.md`, `SEP_SHOCK_LINK_REVIEW_v3.md`, `SEP_SHOCK_LINK_REVIEW_RESPONSE_v3.md`; DECISIONS item 89). The review keeps the architecture. Its five findings are correct and accepted. One of them corrects numbers of draft 3.0: the front it prescribed had small folds between the columns that grew with a finer mesh. The main changes: one spline in angle through smoothed values, 13 instead of 7 outputs in the fit at the hand-over, a check that the release surface does not fold, separate counters for solver and comparison in a restart, and a *same front* rule that looks at all compressions. Eleven decisions, LK-13 to LK-23, are open for the owner. It is a design: nothing is implemented, no solver was run, and no stage L1 to L6 is ordered. The next entry describes draft 3.0 as it was written.
- **The external review of the link proposal is answered, and draft 3.0 is written (31 December 2026)** (`SEP_SHOCK_LINK_PROPOSAL_v3.md`, `SEP_SHOCK_LINK_REVIEW_v2.md`, `SEP_SHOCK_LINK_REVIEW_RESPONSE_v2.md`; DECISIONS item 88). The review keeps the architecture. Its six findings are correct and accepted; its numbers were computed again independently, and one was corrected. The main changes: each piece of the front is certified between its outputs, the solver is asked for ascending output numbers only, position and plasma measurement have separate answers, a restart needs a closing file, and new tests would notice a run without particles. Nine decisions, LK-13 to LK-21, are open for the owner. It is a design: nothing is implemented, no solver was run, and no stage L1 to L6 is ordered. The next entry describes draft 2.0 as it was written.
- **A new draft of the proposal for linking the solver to the SEP particle model was written on 31 December 2026 for external review** (`SEP_SHOCK_LINK_PROPOSAL_v2.md`; DECISIONS items 86 and 87). The owner accepted the recommendations for LK-01 and LK-03 to LK-12 on that day; LK-02 was answered on 28 December (item 65). The solver advances step by step beside the particles, and the SEP model reads the front from a table that grows during the run. Nothing is implemented, and each of its stages L1 to L6 needs the owner's go-ahead. A study of the stored formal run for this draft (`test_output/axisymmetric_mhd/amhd-link-proposal-v2.VM4Ojrw7/`) corrects the first draft: at the nose the tracker follows the front without a gap only from 4.8, 5.9 and 6.2 R☉ on the three meshes, and on the finest mesh it loses it again at times after 8,760 s (20.4 R☉).
- **The first draft of that proposal was written on 26 December 2026 at the owner's request; this entry and the next are kept as they were written then** (`SEP_SHOCK_LINK_PROPOSAL_v1.md`; DECISIONS item 46). It is for the owner's decision. Nothing in it is implemented or authorized, and it changes no code, gate or row. In short: a shock source above the existing solver object, advanced by the SEP model before the first particle step; a sealed shock history as the only thing the particle side reads; a hand-over at 20 R☉ on the axis to the drag law the particle side already has, which is ballistic for zero drag; then the solver is released. It departs from the parent proposal §14 and §3.5 and from term 6 of item 20, which exclude AMPS linkage; that is its first question to the owner.
- **How to build the library into AMPS was worked out on 27 December 2026, on the owner's suggestion** (§3.9 of the link proposal, draft 1.1; DECISIONS item 47). Proposed: the AMPS make build compiles and links the library, selected in the input file with `makefile ExternalModules=models/axisymmetric_mhd`. `ExternalModules` is read by nothing in AMPS today, so the top `Makefile` needs one generic hook and `Config.pl` one change. A scratch build with plain make and the AMPS compiler gives the same bytes of solver data as the CMake build on three example decks (`test_output/axisymmetric_mhd/amhd-make-build.vcsX49sQ/`). It is not decided (LK-12), and nothing is implemented.
- **Parallel operation: the design is accepted by the owner. Step MP0, a measurement, step MP1, a restructuring of the solver with unchanged results, steps MP2a and MP2b, a mesh in several pieces inside one process, step MP3, the pieces in several MPI processes, and step MP4, permanent tests of all this, are done (28 to 31 December 2026).** The library built by default is serial, and formal runs stay serial. With `AMHD_MPI=1` the two-dimensional solver and `amhd-run` run on several processes, as development evidence only (`PARALLELIZATION_PROPOSAL_v1.md`, draft 1.6; DECISIONS items 64 to 85 and 90).
  - **The decision (item 65):** the owner accepted the fourteen recommendations PA-01 to PA-14 and ordered step MP0. Development may run ahead of P7 for steps MP0 to MP3; it qualifies nothing. The makefile accepts `AMHD_MPI=1` since step MP3. Formal runs stay serial.
  - **The goal the owner stated:** the MHD model is advanced during the SEP simulation, as a part of it. This is read as the answer to LK-02 of the link proposal: step by step beside the particles. No link to the SEP model is ordered by it; term 6 of item 20 stands.
  - **The design:** the two-dimensional solver is cut into rectangular pieces, one per process. Every shared face and edge has one writer, as §17 and P8 of the frozen proposal require. Fields are meant to equal the serial ones bit for bit for any layout; ledgers to rounding. One process writes the outputs, in today's formats. OpenMP is a plan only.
  - **Step MP0, the measurement (item 66). Development evidence, taken beside the nightly routine; two identical runs differ by 7%.**
    - One step of the coupled solver on 1,024×256 takes 0.62 s on one core. That is 20.5 minutes per simulated hour at the start of the drive.
    - Where it goes: Riemann problems on faces 47%, cell rates 27%, slopes 8%, edge voltages 5.5%, the ledger sums 3%.
    - One output takes 1.46 s, of which the archive writer 1.12 s. The tracker takes 0.019 s.
    - A small piece of the mesh costs the same per cell as the whole mesh, as a slab or as a wedge.
    - Copies of the serial program side by side keep 98% of their speed at 2, 96% at 4 and 89% at 8.
    - Beside the question: placing the arrays on the heap is 9% faster with identical results; the cell-rate loop costs 180 to 320 ns per cell depending on the mesh, for a reason not established. Neither is acted on.
  - **The same series on a quiet machine (item 81; 30 December 2026, 14:38 to 15:14 CST).** It confirms the first one, and two identical runs differ by 0.4%:
    - one step of the coupled solver on 1,024×256 takes 0.61 s, one output 1.48 s;
    - copies side by side keep 98% of their speed at 2, 95% at 4, 89% at 8 and 77% at 16;
    - a small piece is about 10% cheaper per cell than the whole mesh, so 16 copies together do 14.5 times the work of one process.
    - Evidence: `test_output/axisymmetric_mhd/amhd-mp0.lksZceBw/runs-quiet/`.
  - **Step MP1, the restructuring (items 67 to 69; ordered by the owner on 28 December 2026). Development evidence; nothing formal, nothing qualified. Committed by the owner as `98a3b18`.**
    - What it is: the source of the two-dimensional solver now has three parts. A *piece* holds one rectangle of cells and the loops over them. The *driver* holds the stepping, the ledgers and the public calls, and runs one evaluation as five phases of the piece. A *transport* is called between the phases, where data will cross from piece to piece. A mesh has one piece and the only transport moves nothing: the solver runs as before, in one process.
    - Files: `src/meridian_solver.cpp` changed; `include/amps_mhd/meridian_window.hpp` and the private `src/meridian_transport.hpp` are new. No public interface, test, row, gate, inventory, format or build option is changed.
    - The check is equality with the committed library `23afba9`, built beside it, and not agreement within a tolerance. The committed library was run twice, so that what differs between two runs of the same code is known and nothing else is set aside.
    - **Result: no row and no written number differs.**

      | Check | Result |
      |---|---|
      | Rows of the tier `nightly` (174 tests, 446 rows) and of the group `bounded` (12 tests, 65 rows) | 174 of 174 and 12 of 12 tests pass on both libraries; the 14 known failing rows are the same; no field differs apart from times and tokens |
      | Files of the tier (3,102) | Equal, once the values that name the build are replaced by their partners; 157 restart records have identical record files (89.7 MB) and differ in the line `executable_sha256` and the seal |
      | Whole state: the pilot's two archives on 1,024×256, 200 steps | 100 files, 174 MB, identical byte for byte |
      | Compiler warnings, default and sanitizer build | None |
      | Sanitizer build: its tier (26 tests) and 12 two-dimensional tests | 26 of 26; the two-dimensional tests equal to the committed library's; no sanitizer message |
      | The window with shifted indices | 16,874 comparisons, none different; the check finds all 80 deliberately wrong shifts |

    - Three things a reader should know.
      - Four files of the tier differ and are not results: two tests build the library a second time, and the archive and the dependency list of the changed source differ there.
      - One sanitizer run of the changed library had a test over its time limit while the machine was overloaded. Side by side on free processors the test takes the same processor time on both libraries (204.6 s and 205.4 s), and the repeated battery equals the committed library's. The first run is kept.
      - The changed library is not slower: about 5% faster in four side-by-side pilot runs, for a reason not examined.
    - **The 13 long tests of the group `solar`** (the pulse runs, the wall runs, the campaign and four others) ran on this code on 29 and 30 December 2026, 17.7 hours, on the owner's order (items 71 and 77). They give the results of the library before the step: 483 rows with the same statuses, 228 restart records identical, the archives of all 18 campaign cases equal. The same 4 of the group's 49 tests fail. With this the proposal's check, "every row of every group", is met for all 199 tests.
    - Evidence: `test_output/axisymmetric_mhd/amhd-mp1.ePttVyb2/`.
  - **Step MP2a, a mesh in several radial pieces in one process (items 71 and 72; ordered by the owner on 29 December 2026). Development evidence; nothing formal, nothing qualified; committed by the owner in `8b82ec6` (item 74).**
    - What it is: `MeridianSolver::Create` takes an optional layout, and the solver then cuts its mesh into radial slabs. Each face and edge is computed by one piece. It makes the seams right before any second process exists, and it brings no speed. Without a layout the solver has one piece, as every formal run does.
    - **Result: the cut solver gives the bits of the uncut one, apart from the last digits of the ledger sums, which depend on the order of summation by design.**

      | Check | Result |
      |---|---|
      | One piece against the committed library: tier `nightly` (441 rows of five groups, 157 restart records, the pilot's 174 MB) and group `bounded` | No result differs. 173 of 174 tests passed at first; one test of a reference program ran into its time limit on the loaded machine and passes in 63 s when repeated |
      | Cut against uncut: runs, seams, failures, restart across layouts | 1,684,015 comparisons, none different; the same under the sanitizers |
      | Ledgers | Closure 1.3e-16 cut and uncut (gate 1e-12); they differ by at most 6e-16 of their scale |
      | Planted defects | 78 of 81 found; the other three change no result |
      | The library's own tests with every mesh cut into five pieces | 174 of 174 pass; no row has another status; every differing value is a ledger term |
      | The short tests with the largest number of pieces, up to 256 | No row has another status; every differing value is a ledger term or follows from the measured speed |

    - Speed in one piece: about 3% slower than the committed library (9.58 s against 9.30 s in a pilot run), for a reason not examined.
    - **Not shown:** the 13 long tests on this code; several processes. Cuts in angle came with step MP2b.
    - Evidence: `test_output/axisymmetric_mhd/amhd-mp2a.0fjW0uuH/`.
  - **Step MP2b, angular seams and corners (items 75 and 76; ordered by the owner on 30 December 2026). Development evidence; nothing formal, nothing qualified; staged for the owner's commit (item 78).**
    - What it is: the mesh can be cut into any grid of pieces, `pr × ptheta`. Where a radial and an angular cut cross, four pieces share one edge; one of them computes it. With this every kind of seam that a parallel run needs exists and is checked in one process.
    - **Result: as in step MP2a, the cut solver gives the bits of the uncut one, apart from the last digits of the ledger sums.**

      | Check | Result |
      |---|---|
      | One piece against the committed library: tier `nightly` (441 rows of five groups, 157 restart records, the pilot's 174 MB) and group `bounded` | No result differs; 174 of 174 tests pass |
      | Cut against uncut: runs, seams, corners, failures, restart across layouts | 19,629,706 comparisons, none different; the same under the sanitizers |
      | Ledgers | Closure 1.5e-16 cut and uncut (gate 1e-12); they differ by at most 1.1e-15 of their scale |
      | Planted defects | 148 of 153 found; the other five change no result |
      | The library's own tests with every mesh cut into 3×3 pieces | 174 of 174 pass; no row has another status; every differing value is a ledger term or follows from one |
      | The short tests on the finest grid of every mesh, up to 16,384 pieces | No row has another status; every differing value is a ledger term or follows from one |

    - Speed in one piece: 8.84 s against 8.96 s with the committed library in a pilot run. In 4×4 pieces 9.26 s.
    - **Not shown:** the 13 long tests on this code; several processes.
    - Evidence: `test_output/axisymmetric_mhd/amhd-mp2b.VGE2zsBZ/`.
  - **Step MP3, several processes (items 79 and 80; ordered by the owner on 30 December 2026). Development evidence; nothing formal, nothing qualified, nothing staged or committed.**
    - What it is: each piece of the mesh lives in an MPI process of its own. `amhd-run`, built with `AMHD_MPI=1`, takes `mpirun -np N` and `--grid PRxPTHETA` for the meridian and the cap decks. One process reads and writes all files, in today's formats. A run can be stopped and continued on another number of processes.
    - The library itself names no MPI function: it uses an interface, `ProcessGroup`, and the separate library `amhd_mpi` implements it on a communicator that the caller gives. That is the form in which the SEP model could call it later. No such link exists.
    - **Result: on any number of processes the solver gives the bits of the uncut one, apart from the last digits of the ledger sums.**

      | Check | Result |
      |---|---|
      | The program without MPI against the committed library | Tier `nightly` 174 of 174, tier `sanitizer` 26 of 26, group `bounded` 12 of 12; no row differs, except those that measure the time of the run itself |
      | The library's own tests on the MPI build, in one process | Tier `nightly` 174 of 174; status, threshold and value of all rows equal those of the build without MPI, except three that measure the speed and the memory of the run itself |
      | The solver on 1, 2, 3, 4, 6 and 9 processes against one piece: runs, seams, failures, restart, different arguments | Up to 45,558,941 comparisons in one run, none different; the same under the sanitizers on 1, 2 and 4 processes |
      | `amhd-run` on 1, 2, 3, 4 and 6 processes against the program without MPI | 661 runs, 31,836,185 values in 21,413 files, no unexpected difference |
      | Ledgers | Closure at most 3.4e-16 (gate 1e-12); they differ from one piece by at most 1.2e-14 of their scale (18 processes, 1,024×256) |
      | Planted defects | 127 planted. The number first given here, 124 found, rested on 42 void verdicts (item 84). All 42 have been tried again since, most of them against the tests of step MP4: 40 are found, one of them only by a change of the list (PT-11), and 2 change no result |
      | Two independent reviews of the code | One real defect and smaller points, repaired; the second review found nothing that blocks |

    - Speed (a diagnosis, not a gate): one coupled solver on 1,024×256, radial slabs, on the quiet machine. One step takes 0.543 s on one process; on 2, 4, 8, 12 and 16 processes it is 1.9, 3.6, 7.1, 10.1 and 12.5 times faster. More than 16 bring nothing here. A whole run of 164 steps with two cuts goes from 97 s to 12.4 s on 16 processes (7.8 times), because the output stays on one process. The results of these runs are equal too: 710,743,572 values, none different.
    - **Not shown:** the 13 long tests on this code; more than one machine; another MPI library than Open MPI 4.0.3; more than 24 processes.
    - Evidence: `test_output/axisymmetric_mhd/amhd-mp3.kJyFHIRE/`.
  - **Step MP4, permanent tests of the solver on several pieces and processes (items 82 to 85 and 90; ordered by the owner on 30 December 2026). Done on 31 December 2026. Development evidence; nothing formal, nothing qualified.**
    - The list is `PARALLEL_TEST_PROPOSAL_v1.md`: two groups with 138 rows, approved by the owner with the decisions PT-01 to PT-07. After the first runs the owner approved seven changes, PT-08 to PT-14, which make 141 rows: 67 and 74. `parallel` runs inside one process, `parallel-mpi` on 1 to 4 processes. The manual describes them in Section 7.13.
    - **Final runs** (copy `d5`, the list with 141 rows; 31 December 2026):

      | What | Build | Result |
      |---|---|---|
      | `parallel` | default, MPI, sanitizers | 67 PASS and 10 DIAGNOSTIC in each; receipts PASS; no sanitizer message |
      | `parallel-mpi` | MPI, quiet machine | 74 PASS and 4 DIAGNOSTIC; receipt PASS |
      | `parallel-mpi` without the speed rows | MPI with sanitizers | 74 PASS; no sanitizer message |
      | Tier `nightly` with the changed runner | default, quiet machine | 174 of 174 tests; the 441 rows equal those of step MP3, except three that measure the speed and the memory of the run itself |

    - Speed (a diagnosis, not a gate): on 512×128 the solver is 1.9, 2.7 and 3.5 times faster on 2, 3 and 4 processes than on one.
    - **First runs** (copy `d1`, the list with 138 rows):

      | Group | Build | Result |
      |---|---|---|
      | `parallel` | default, MPI, sanitizers | 65 PASS, 1 FAIL and 10 DIAGNOSTIC in each; no sanitizer message |
      | `parallel-mpi` | MPI | 72 PASS; the speed rows have not run |

    - **The failing row was `fault.voltage_not_sent`.** It is a control that must detect a planted defect, and it was approved with a case in which the defect cannot be seen yet. The solver was not at fault. PT-08 corrects the case.
    - A test that is stopped at its time limit leaves no process behind.
    - **Planted defects:** the 127 of step MP3 and 131 of step MP2b. As approved, the list finds 204. Gaps of the programs are closed for 7 more, 9 have no effect, the changes PT-09 to PT-14 find 20, and 18 are left and named in item 84. None of the 18 is known to change the state that the solver computes; one changes a number in the header of an archive, on one process as well.
    - Evidence: `test_output/axisymmetric_mhd/amhd-mp4.Q0TETdns/`.
  - **Not started:** step MP5 and the OpenMP steps. Each needs the owner's go-ahead.
- **A nightly test program was proposed on 27 December 2026, at the owner's request; steps N1, N2, N3, N4 and N6 are done** (`NIGHTLY_TEST_PROPOSAL_v1.md`, draft 2.0; DECISIONS items 48 to 62). The existing stand-alone tests, unchanged: three builds and nine groups every night, about 2.2 hours on four cores; the full solar group weekly and later. On the owner's direction they are built the AMPS way, without CMake: a test application `test/srcAxisymmetricMHD`, configured with `Config.pl` and built with make, whose `amps` runs the tests. CMake was retired on 28 December 2026, after the formal scripts in their make form had reproduced the runs of record (step N6). It was pushed on 28 December 2026 (step N5, the owner's) and ran for the first time that night: 203 PASS, 12 FAILED, the 12 being the known limitations. **The commit that added the library also stops the family `core` of the nightly, whose component inventory had no entry for it; the repair is applied and staged on the owner's word, and works from the first night after it is pushed (items 73 and 74).**
  - **Decided by the owner on 27 December 2026 (item 50):** make and a runner in place of CMake and CTest, the test application, and separate test programs (NT-10 to NT-12).
  - **Decided by the owner on 27 December 2026 (item 56):** CMake is retired in step N6, not kept beside make. The digest watch and the weekly full solar group are added in step N7; this answers NT-04 and NT-07. Step N6 was then carried out ahead of N4 and N5 on the owner's order (items 59 and 60); step N7 is not started.
  - **Decided by the owner on 28 December 2026 (items 61 and 62):** NT-01 to NT-03, NT-05, NT-06, NT-08 and NT-09 as recommended, and step N4 started. Then, changing NT-01 for one test: "i need one nightly test registered in Table because that is aldo an example of how to compile/run/analyze; and the rest of the test should be executed as you do it now".
  - **The library, the test application and steps N6 and N4 are committed** (items 57, 58 and 63): the owner's commits `09aa002` (the library, 310 files) and `0657a9e` (the four files of the application and two records), both of 27 December 2026, `484a852` (step N6, 29 files, the removal of 17 among them; 28 December 2026, 11:40 CST) and `23afba9` (step N4, 12 files; 28 December 2026, 19:04 CST). The first three were recorded as `a048540`, `22a8326` and `e7fc03d`; a pull with rebase before the push gave them new names, with the same files of the library and the application. The owner pushed them on 28 December 2026 at 19:04 CST (step N5; the reflog of `origin/master` reads "update by push"). Two test scripts that the rule `*build*` of the top `.gitignore` hides were added by name. Files that are changed later are staged by the implementer, not committed.
  - **Step N6 is done: CMake is retired (items 59 and 60). It is development evidence, not a formal run.** The library has one build, its `makefile`, and one way to run the tests, the test table with the runner. The 15 CMake files and the two scripts that called CMake are removed; they can be read in commit `a048540`. The owner committed the removal as `e7fc03d`.
    - The three formal scripts `run_review.sh`, `run_stage_a.sh` and `run_stage_b.sh` build with the library's makefile and run the groups with the runner. The test table has one variable more, `campaign_cores`, for the processors of the cap campaign; with it the runner's list equals CTest's in all 199 tests.
    - Before the removal the three scripts ran in their make form, as development runs (`amhd-dev-n6-review.r2hDaorA`, `amhd-dev-n6-stage-a.x3oyJHaH`, `amhd-dev-n6-stage-b.CC5KEJfl`; 27 December 2026, 13:03 CST, to 28 December 2026, 09:30 CST). Together they ran all 199 tests.
    - Part 1, against `amhd-review.UyV8T8Ux`: the 510 rows of the three builds, every verdict, every receipt line, the solver data of the four decks and the Lagrangian reference files are equal.
    - Stage A, against `amhd-stage-a.3M5o3TCj`: the 130 rows of `general` and `meridian`, the receipts and every verdict that the record holds are equal. 24 tests of the groups `reference`, `reference-ladder` and `archive` are newer than that record; they pass, with the verdicts of the stage B record.
    - Stage B, against `amhd-stage-b.kVHLOclh`: 318 of the 321 solar rows of the record are equal, the 5 FAIL rows fail again, every verdict that the record holds is equal, and the campaign ran the same 18 cases, all with exit status 0. Three rows differ: `cap.pilot.cell_steps_per_second`, `cap.pilot.peak_resident_GiB` and `cap.pilot.projected_core_hours`, which measure the speed and memory of the run, as in step N3. The tests newer than the record give, as stated in advance, the six `wall.*` rows FAIL and the eleven `.r2` rows SKIP; the receipt reads FAIL, as in the record.
    - After the removal: the three builds end with status 0 and without a warning, and every object, library and program is byte-identical to that of the build before the removal, except the three objects that compile in a digest of the sources and the programs that hold them. The runner lists the same 199 tests. The groups `general`, `bounded`, `archive`, `reference`, `analysis` and `run2d` pass, and the 103 rows of `general` and `bounded` are equal to those of the part 1 run. The test application builds with `Config.pl` and `make amps` in a fresh copy, with an `amps` byte-identical to that of step N3. No script of the library calls `cmake` or `ctest`.
    - The manual (chapters 2, 5, 7 to 12), this file, `README.md` and `archive/README.md` describe the make build and the runner. The READMEs below `reference/` still describe the CMake build of the references; they lie in the frozen reference tree and are left for the owner (item 60).
  - **Step N1 is done (item 51). It is development evidence, not a formal run.** The library has a `makefile` that builds every library and program without CMake. Compared with the CMake build of the same source:
    - the makeup of all 113 targets has 0 differences;
    - 173 of 174 objects, all 18 libraries and 88 of 89 programs are byte-identical. The exception, `amhd-run`, differs only in the source identity it records, which now counts the makefile;
    - the seven example decks give the same solver data;
    - the groups `general` and `bounded` give the same 103 rows, all PASS;
    - the variants without the solar part and with the sanitizers build, and agree with CMake in the same way.
  - **Step N2 is done (items 52 and 53). It is development evidence, not a formal run.** The library has a test table, `tests/test_table.txt`, and AMPS has the runner that reads it, `test/srcAxisymmetricMHD/main.cpp`. Six shell scripts stand in for the CMake scripts that 19 tests use. On a make build, beside CTest on the same programs:
    - the runner lists the same tests as CTest in five builds (199, 127, 192, 199 and 192 tests), with the same group, working directory, time limit, fixtures, predecessors and command for each;
    - the groups `general`, `bounded`, `archive`, `analysis`, `run2d` and `reference` give the same verdict for every test: 99 of 99 passed in both;
    - `general` and `bounded` give the same 103 rows as the CMake build, all PASS;
    - a build without the solar part lists 127 tests and passes `general` and `bounded` the same way.
  - **One difference was found and repaired in step N2.** CMake makes three directories for the reference tests when it configures a build. A make build did not have them, and 7 tests of `reference` failed in the first run. The table now names these directories and the runner makes them. No test program, row or gate was involved (item 52, amendment of 03:43 CST).
  - **Step N3 is done (items 54 and 55). It is development evidence, not a formal run.** AMPS has the test application `test/axisymmetric-mhd`: the input file `input/test/axisymmetric-mhd.input`, and in `test/srcAxisymmetricMHD/` a `makefile` and `main_lib.cpp` beside the runner. It was built and tried in a copy of the checkout, because the checkout itself is configured for another application:
    - `Config.pl` and `make amps` end with status 0 and without a warning; `amps` is the runner; the library's source directory is unchanged by the build;
    - a second build with the top `Makefile` of the checkout as it stands gives a byte-identical `amps`;
    - `amps` lists the 199 tests of step N2 and passes the runner's self-test, 76 checks;
    - 186 of the 199 tests ran through it, in 2 h 20 min on four cores. Every test has the verdict of the formal job: 185 passed, and the receipt of `solar` failed, as it must when part of the group is run;
    - the 321 rows of part 1 against `amhd-review.UyV8T8Ux` and the 92 rows of `meridian` against the stage A and stage B jobs are equal in status, measured value, unit, threshold and comparison; the receipts have the same status lines;
    - the rows recorded as FAIL in the formal jobs are FAIL again (2, 4 and 6), and a test over its time limit is reported as TIMEOUT.
  - **Three rows of the short solar tests differ from the run of record, of 89 compared.** `cap.pilot.cell_steps_per_second`, `cap.pilot.peak_resident_GiB` and `cap.pilot.projected_core_hours` measure the speed and the memory of the run, not the solution. They are DIAGNOSTIC rows without a threshold and differ between any two runs, also between formal jobs. They are reported as differences; the criterion was not changed. Whether such rows are taken out of the requirement is open for the owner (item 55).
  - **Covered since step N6:** the 13 tests of `solar` that the trial of step N3 did not run ran in the stage B development run of step N6.
  - **Step N4 is done (items 61 and 62). It is development evidence, not a formal run.** The nightly gets two parts, both in the family `model-axisymmetric-mhd`; MANUAL §7.12 describes them.
    - *The Table test `test/axisymmetric-mhd`* (`MakefileTest/Table`). It builds the test application the AMPS way, runs the group `bounded` and checks its receipt: the worked example of compiling, running and checking the library.
    - *The command runner `model-axisymmetric-mhd`* (`utility/nightly/runners.json`, the last of the night). It runs `test/srcAxisymmetricMHD/nightly.sh`, which makes the builds without the solar part and with the sanitizers (two new goals of the application's makefile). It then runs the runner's tiers `nightly` (174 tests: nine groups and 35 short solar tests) and `nightly-sanitizer` (`general` and `bounded` under the sanitizers, 26 tests).
    - *The runner* has the options `--tier`, `--results` and `--results-label`, and a default for `--build`. It writes one row per test with the counts of its library rows, and one FAILED row for each of the 12 rows that the inventories record as FAIL. Without `--tier` its lists are byte-identical to those of step N6.
    - *The trial,* in a fresh copy with the configuration of the nightly on passion, met every requirement fixed in advance:
      - every step ended with status 0;
      - the nightly's reader took all 227 rows: 215 PASS, and the 12 recorded rows FAILED with their inventory lines;
      - all 186 + 26 tests passed with the verdicts of step N6;
      - the rows of seven groups equal those of step N6, and 90 of the 93 rows of the short solar tests. The three pilot rows differ, as in steps N3 and N6;
      - it took 150 of its 240 minutes.
    - *The Table test,* tried stage by stage, passed in 4 min 17 s with the same 65 rows. Its check stage reports FAILED, with the finding, on each of three injected faults.
    - *Self-tests:* the runner's (76 and 60 checks) and that of `nightly.sh` (25) pass. The nightly's own check passes, and its unit tests give the result of before the change.
    - *Not run every night:* the 13 long solar tests, among them the receipt of `solar`. The weekly full solar group is step N7.
    - The owner committed the twelve files of step N4 as `23afba9`: those of the library and the application, `MakefileTest/Table` and the three files of `utility/nightly/` (DECISIONS items 62 and 63).
  - **Step N5, the push, is done by the owner** (item 63). The nightly routine reads the Table and the runners from GitHub, so the first night with the library's tests is the one of 28 December 2026: 203 PASS and 12 FAILED in 181 minutes, the 12 being the known limitations (item 73).
  - **Not started:** the digest watch and the weekly full solar group (step N7). It needs the owner's go-ahead.

- **The library was moved on 26 December 2026 from `src/axisymmetric_mhd/` to `src/models/axisymmetric_mhd/`** by the owner's decision (DECISIONS item 45). No file changed in the move. Every formal job named in this file was made from the old place, and the commands recorded with those jobs name it; today the same scripts are run as `sh src/models/axisymmetric_mhd/tests/...` from the AMPS root. The evidence stays under `test_output/axisymmetric_mhd/`. No formal run has been made from the new place. A development check from it (26 December 2026, 02:50 to 03:18 CST; `test_output/axisymmetric_mhd/amhd-dev-move.5BQo7ujK/`) builds every target without a warning and gives the four part-1 groups with the receipts of record; its 321 rows and diagnostics equal those of the formal part-1 job `amhd-review.UyV8T8Ux` in name, status, value and threshold. The groups of stage A and stage B were not run from the new place.

- **Part 1** is complete with two accepted limitations. Its evidence is the formal job `amhd-review.kAueQdZq` of 20 December 2026, described in the sections below, the sixth formal job `amhd-review.ENNQAC3i` of 21 to 22 December 2026, which repeats it on the source with stage B, the seventh, `amhd-review.HccLFakK` of 22 December 2026, which repeats it on the source with the shock-front switch, and the eighth, `amhd-review.w3VQrGmb` of the same day, which repeats it on the code digest of the formal stage B run of record (one test program of the group `solar` had changed after the seventh; DECISIONS item 36). The ninth, `amhd-review.UyV8T8Ux` of 23 December 2026, repeats it on the code digest of the current formal stage B run, which has the finer comparison of DECISIONS item 38. Every row is identical in each.
- **Part 2 was granted in two stages** by the owner (DECISIONS item 20). **Stage A: the receipt of the current formal run reads PASS WITH 6 ACCEPTED LIMITATIONS. It is not a clean pass.** Six rows fail on record against unchanged gates. They failed in the first formal run, whose receipt was FAIL, and the owner then accepted them as limitations (DECISIONS item 29). **Stage B is not qualified. Its current formal run, made with the shock-front switch, has 120 PASS and 3 FAIL of 123 rows, with no ERROR and no SKIP; the receipt reads FAIL** (job `amhd-stage-b.usqtPnL3`, 22 December 2026; the end of this paragraph describes it). **In its first formal run 103 of the 106 rows passed and 3 failed; the receipt read FAIL** (job `amhd-stage-b.npw2OynC`, 21 December 2026). The owner approved its gates on 20 December 2026 (DECISIONS item 30: 106 expected rows, 6 diagnostic prefixes) and decided on 21 December 2026 how three tracker rows judge the jump residual (item 33; no gate changed). Every predecessor of the stop rule passed, the timing pilot projected the cap campaign inside its budget, and the campaign of fifteen cases was made inside the run. The three failing rows are comparisons of §16: the normal speed of the front (2.86% against 2%) and its compression (5.00% against 2%) between 512×128 and 1,024×256, and the face-phase comparison (2.13 against 1). Two mechanisms were found from the archives after the run. At the edge of the drive the front converges at about first order, so the two meshes differ by more than the gate. And the shock front of the two-dimensional solver with the HLLD pair is unstable to a column-to-column pattern that grows in time and faster on a finer mesh; the two-wave and the first-order control do not show it. All scored samples of the base comparison lie at 40° and 45°; inside the cap the mesh 512×128 gives none. No gate, row, definition or source file was changed because of the result. The section [First formal stage B run](#first-formal-stage-b-run-21-december-2026) holds the rows and the analysis. **On 22 December 2026 the owner decided** (DECISIONS item 34) that the HLLD pair receives a cure for the instability, designed and approved before any code; that the three failing rows stay FAIL until the rerun after the cure; and that the question of samples inside the cap waits for that rerun. **The owner approved the design of the cure on 22 December 2026** (DECISIONS item 35; see [Shock-front switch](#shock-front-switch-design-approved-on-22-december-2026-and-implementation)): a published shock sensor marks the cells of a strong shock, and the faces of those cells take the two-wave flux. It adds 17 rows to the 106, and the inventory now lists 123. **The switch is implemented. In development all 15 of its unit rows pass; two of them failed as their fixtures were first written and are judged by an amendment that the owner accepted on 22 December 2026 (DECISIONS item 36). The dry run at the resolution of record is within the gate of the odd–even measure on all three cases (1.6e-5, 1.3e-5 and 2.4e-13 against 1e-3). The formal part-1 rerun on the new source reproduces all 510 rows (job `amhd-review.HccLFakK`). The formal stage B rerun is made (job `amhd-stage-b.usqtPnL3`, 22 December 2026, 10:53 to 19:52 CST, on the source with the amended test; an earlier start, `amhd-stage-b.fS1AVfi6`, was stopped before its campaign when the owner decided on the two rows). 120 of the 123 rows pass and 3 fail; the receipt reads FAIL, and stage B stays not qualified.** All 17 rows of the switch pass: the odd–even measure of the front reads 8.2e-5 against 1e-3 over ten arms, where the control without the switch gives 2.4e-2 on 1,024×256, and the zero-drive runs switch no face. All 106 rows of the first formal run keep their status. The three failing rows are the three that failed before, against unchanged gates: `cap.u16.normal_speed` 2.81% against 2%, `cap.u16.compression` 5.09% against 2%, and `cap.u16.face_phase` 1.45 against 1 (it was 2.13). The switch removed the instability and, with it, the disagreement between the meshes on the axis. What remains is the first-order convergence on the flank of the front, which DECISIONS item 35 named as outside the reach of the switch. All scored samples of the base comparison still lie at 40° and 45°. **The owner decided on the two questions that item 34 had left for this rerun (DECISIONS item 37, 22 December 2026): the base comparison must contain samples inside the cap, by a finer pair of meshes whose design is approved before any code and any output, and the three rows stay FAIL and open until that comparison is in. The owner approved the design on 22 December 2026 (DECISIONS item 38): one case on 2,048×512, compared with 1,024×256 by the rules of the base comparison, with eleven new rows. The inventory now lists 134 rows.** **The formal run with that comparison is made (job `amhd-stage-b.kVHLOclh`, 22 to 23 December 2026): 129 PASS and 5 FAIL of 134 rows; the receipt reads FAIL, and stage B stays not qualified.** Nine of the eleven new rows pass and two fail. Inside the core of the drive, at 0°, 15° and 25°, the meshes 1,024×256 and 2,048×512 agree within every gate of §16, on 81, 77 and 43 scored outputs; the comparison of record before had no sample there. `cap.finer.compression` fails with 3.03% against 2% and `cap.finer.normal_speed` with 5.58% against 2%, both at 45°, on the flank of the front. The compression on the flank converges more slowly than first order between the three meshes. The three rows of §16 that failed before fail again with the same values, and all 123 earlier rows keep their status. **The owner decided on 23 December 2026 that the five rows stay FAIL for now and that a read-only study of the flank comes first (DECISIONS item 39). The study is made.** The jump that the front's own motion implies agrees between 1,024×256 and 2,048×512 to 0.4% at 45°, and the density farther behind the front to 0.7% or better. What differs is the solution within about 15 cells behind the captured front, where the tracker reads and from where it extends a straight line to the front. **On 24 December 2026 the owner approved a second reading of the front's normal and compression (DECISIONS item 40). Its known-answer check on a prescribed field passes, 8 of 8 rows, in a development build, after the owner's decision of item 41. Its known-answer check on a plane shock computed by the solver (part D) was run on 25 December 2026 by the owner's decision of item 42 and gave 6 FAIL of 6 rows: the shock that the solver forms from the jump of that test is stronger than the exact one, so those rows do not test the reading. The work stopped there, as the approved order says; the campaign rows of the item were not run and no formal run was made. On 25 December 2026 the owner decided that this test is replaced, on paper first (DECISIONS item 43). The owner approved the design of the replacement on 25 December 2026 (DECISIONS item 44): a plane shock that leaves the reflecting equatorial plane, with six rows `wall.*` in place of the rows `incline.*`. The inventory was changed before any code. The test is written. Its development runs on 512×128 and 1,024×256 (25 to 26 December 2026) gave 6 FAIL of 6 rows: the tracker refused every scored sample on both meshes, because a ripple of the solver behind the front joins the front's ridge as second layers. The ripple is as strong on the finer mesh. The rows say nothing about the second reading. The work stops there, as the approved order says. What is done with this test is open for the owner.** How the five rows are recorded stays open for the owner. See [Second reading of the front](#second-reading-of-the-front-decisions-item-40-24-december-2026), [Flank study](#flank-study-decisions-item-39-23-december-2026), [Third formal stage B run](#third-formal-stage-b-run-22-to-23-december-2026-with-the-finer-comparison) and [Finer comparison of the cap](#finer-comparison-of-the-cap-decisions-item-38-implementation-and-development-results-22-december-2026). See [Second formal stage B run](#second-formal-stage-b-run-22-december-2026-with-the-shock-front-switch).
- **The stage A gates were approved before any solver result existed.** The owner approved DECISIONS item 21 and the expected rows on 20 December 2026, before any test that drives the two-dimensional solver was run. The development history is under [First runs under the approved gates](#first-runs-under-the-approved-gates-20-december-2026-development-results).
- **Current formal stage A run: 72 PASS, 6 FAIL of 78 rows; no ERROR, no SKIP; receipt PASS WITH 6 ACCEPTED LIMITATIONS** (job `amhd-stage-a.3M5o3TCj`; see [Second formal stage A run](#second-formal-stage-a-run-20-december-2026-after-decisions-item-29)). The six FAIL rows are the accepted limitations: five are the order of accuracy on the coarsest mesh pair (three order rows and the two fault controls that depend on them), and one is the angular-momentum row of the torsional wave. Every row of the first formal run is reproduced with identical status, value and location. The one new row, `wave.torsional.polar_regularity`, passes (0.29 against 1). No gate was changed.
- **First formal stage A run: 71 PASS, 6 FAIL of 77 rows; receipt FAIL** (job `amhd-stage-a.pc6z8c7c`; see [Formal stage A run](#formal-stage-a-run-20-december-2026)). It is kept as the record that the six rows failed before the owner decided on them.
- **Three production changes were made after the first runs, each accepted by the owner on 20 December 2026:**
  - DECISIONS item 25: the conservation ledger divides by the sum of the absolute operands, as its gate says (followed three failing rows).
  - DECISIONS item 26: the drift of the flux imbalance is measured against the local scale of v3 §11 (followed one failing row).
  - DECISIONS item 27: on a face the toroidal components use the second moment and the line mean of the lever arm (a defect next to the polar axis that no row measures; it changes the status of no row).
- **The two-dimensional path of `amhd-run` exists and is experimental** (stop and resume, restart payload, the manifest entry for the class of the initial data; MANUAL §11.11). Its 197 checks pass in the implementer's build and again as a supporting step of the current formal stage A job; they are outside every receipt group. Nine of its rules are proposals that await the owner (DECISIONS item 28). The tenth, the piston-ramp rule, was decided by DECISIONS item 29: every piston run is labelled until a ramp threshold is set. See [the run path](#two-dimensional-run-path-of-amhd-run-20-december-2026-development-results-outside-every-receipt-group).
- **The part-1 numbers describe the present source.** Stage A added files and changed part-1 files (listed under [Changes to part-1 files](#changes-to-part-1-files)), and DECISIONS item 29 changed the manifest of `amhd-run`. A fresh formal part-1 run was made after each (`amhd-review.Q7wTbphR`, then `amhd-review.kAueQdZq`; both on 20 December 2026). Each reproduces every scored row of the job before it with identical status, value and location; the outputs of the four planar runs are byte-identical except the manifest, which has the new entries. Stage B added files and changed further library files, and a sixth formal run followed it (`amhd-review.ENNQAC3i`, 21 to 22 December 2026, library code digest `9b26cb66…53e7`, the digest of the formal stage B job): general PASS, bounded PASS, planar-release PASS WITH 2 ACCEPTED LIMITATIONS, qualification PASS, in the main build and, where they apply, in the build without the solar packs and in the sanitizer build. All 510 rows of the three builds are identical to the fifth job in status, value, gate and location; the outputs of the four planar runs are byte-identical except two lines of each manifest (the path and the hash of the executable). The shock-front switch changed library files again, and a seventh formal run followed it (`amhd-review.HccLFakK`, 22 December 2026, library code digest `22181c7b…0f7d`): the same four receipts in the three builds, all 510 rows identical to the sixth job in every field except the clock and the identity of the job, and the outputs of the four planar runs byte-identical except the same two lines of each manifest. The stage A rows are reproduced too: the groups `general` and `meridian` of the formal stage B job hold the 130 rows of `amhd-stage-a.3M5o3TCj` with identical status, value, gate and location.
- Nothing is committed.

## Part 2, stage A (receipt PASS WITH 6 ACCEPTED LIMITATIONS)

### Decisions

| Item | Content | State |
|---|---|---|
| DECISIONS 20 | Part 2 granted in two stages on seven terms | Owner's decision ("yes; proceed") |
| DECISIONS 21 | Stage A gates and test families, written before any two-dimensional solver code existed; fixtures and readings added on 19 December before any solver result | **Approved by the owner on 20 December 2026** ("i … agree with item 21"), before the first solver test was run |
| DECISIONS 22 | Choices made in the two-dimensional update (fifteen, a–o) and the list of what is not yet implemented | For the owner's review; none is approved |
| DECISIONS 24 | Design A: the owner accepts the recommendations DA-01 to DA-13; the base-height test V14 gains a base at 1.012 R☉; 1.05 R☉ stays the default base | Owner's decision of 20 December 2026. Not the stage B go-ahead; no design A implementation is authorized |
| DECISIONS 25 | The ledger scale is corrected to the sum of the absolute operands, after three rows failed in the first run | **Accepted by the owner, 20 December 2026** ("i accept the ledger fix; continue") |
| DECISIONS 26 | The drift of the flux imbalance is measured against the local scale of v3 §11, with a rule for binary64 underflow, after `wave.loop.ct_drift` failed | **Accepted by the owner, 20 December 2026** ("i accept item 26 and the lever fix; continue") |
| DECISIONS 27 | On a face the toroidal components use the second moment and the line mean of the lever arm instead of its area mean. Found through the unscored polar record of the torsional wave; changes the status of no row | **Accepted by the owner, 20 December 2026** ("i accept item 26 and the lever fix; continue") |
| DECISIONS 28 | Ten choices made in the two-dimensional path of `amhd-run` (label wording, the rules for the class of the initial data, the restart payload, the resume rules, a cell bound) | For the owner's review; none is approved. Choice c (piston ramp) was decided by item 29 |
| DECISIONS 29 | After the stage A report: the six failing rows stay FAIL and are accepted limitations of stage A; a scored row for polar regularity is added; every piston run is labelled until a ramp threshold is set; the §6 magnetic-energy record does not apply | **Owner's decision of 20 December 2026** ("i accept your recommendations; continue;"). The implementer reads "continue" as the stage B go-ahead and limits the first step to writing the stage B gates for approval |
| DECISIONS 30 | Stage B gates and test families, written before any stage B code exists: the verification wind and the static control, the quiet-state interface, the driven cap and matched columns, the tracker, the §16 limits and the archive; 106 expected rows and 6 diagnostic prefixes for a new group `solar`; nine choices put to the owner | **Approved by the owner on 20 December 2026**, recorded at 13:37 CST before any stage B code ("i accept your recommendations; continue", in answer to the question quoted in the item). The approval covers the gates, the 106 rows, the 6 prefixes, the recommendation on each of the choices a to i, and two additions: pre-declared layer diagnostics (`cap.layer.`, no vote) and the rule to stop and report before the cap campaign if a predecessor row is not PASS. Two figures of the item were corrected before the approval (the pulse resolution, the steepening time of the drive); no gate changed |

No two-dimensional solver result was scored before item 21 was approved (term 4): the approval was recorded at 00:27 CST on 20 December 2026, and the first solver test started at 00:33 CST. The expected rows of the stage A group are in `tests/expected/meridian.txt` (77 named rows, 3 diagnostic prefixes), written before the solver produced any result. A change of any gate or row now needs a versioned decision. DECISIONS item 29 is the first such decision: since then the inventory has 78 named rows, six of them of the class `LIMITATION` (SHA-256 `dfccc9be…71cf70`).

### Second formal stage A run (20 December 2026, after DECISIONS item 29)

The run was made with `tests/run_stage_a.sh` on the source after DECISIONS item 29. **Its receipt reads PASS WITH 6 ACCEPTED LIMITATIONS: 72 rows PASS and 6 FAIL of the 78 named rows.** No row is ERROR or SKIP. This is not a clean pass. The six rows are those that failed in the first formal run. They fail again with the same values and are reported as FAIL; no gate, value or solver file changed.

- **Job:** `test_output/axisymmetric_mhd/amhd-stage-a.3M5o3TCj/`, 11:12 to 12:59 CST.
- **Command:** `taskset -c 30,31 sh src/axisymmetric_mhd/tests/run_stage_a.sh`, from the AMPS root (two CTest jobs).
- **Identity:**
  - revision `1dfd438956573b8a6c1a6e4e0f576d3069299258`; the library is untracked;
  - library code digest `1df1879495157cc0fac3bea3ad5dc1ba0c474d21f5324c1625a9a1fb1c42e278` (167 non-Markdown files; the same list as the part-1 job `amhd-review.kAueQdZq`);
  - inventory `tests/expected/meridian.txt`, SHA-256 `dfccc9be…71cf70` (78 named rows, six of the class `LIMITATION`, 3 diagnostic prefixes);
  - g++ 9.4.0, CMake 3.16.3, Release, `-DAMHD_SOLAR=ON -DAMHD_MPI=OFF`, serial; the build has 0 warnings.
- **What changed in the source since the first formal run** (eight files, none added or removed; `part2-stage-a/development-20261220/source-changes-item29.txt`): the inventory, the vote on the polar measure and the `--expected-fail` option in `tests/test_meridian_runs.cpp`, the piston label in the two paths of `amhd-run` with its checks, the stage A script, and the test wiring in `cmake/AmhdTests.cmake`. No solver, mesh, pack or reference file changed.

| Step | CTest | Result |
|---|---|---|
| `reference` | 33 of 33 | pass |
| `reference-ladder` | 17 of 17 | pass. The four ring reference files are identical to those of the first formal run except the two header lines that hold the command and the wall time |
| `archive` | 10 of 10 | pass (outside the receipt groups) |
| `general` (part 1) | 14 of 14 | RECEIPT PASS; 38 rows PASS |
| `run2d` (supporting; no inventory, no receipt) | 5 of 5 | 197 checks: PASS 197, FAIL 0, ERROR 0, SKIP 0 |
| `meridian` | 13 of 13: the nine tests of the group and the four ladder runs, which the ring test now requires as a fixture | **RECEIPT PASS WITH 6 ACCEPTED LIMITATIONS**. 92 rows: PASS 72, FAIL 6, ERROR 0, SKIP 0, DIAGNOSTIC 14 |

CTest reports no failed test in `meridian`. The two tests that write the six rows, `meridian.loop` and `meridian.torsional`, are told to expect exactly those rows (`--expected-fail`) and exit 0 only when they, and no others, fail and no row is SKIP or ERROR. The receipt checks the same statuses independently from the inventory. The FAIL rows are in the receipt, by name.

| Family | Named rows | PASS | FAIL | Diagnostic rows | Wall time | Against the first formal run |
|---|---:|---:|---:|---:|---:|---|
| `kernel` | 24 | 24 | 0 | 0 | 188 s | identical: status, binary64 value, gate and location of every row |
| `solver` | 23 | 23 | 0 | 0 | 0.4 s | identical |
| `balance` | 7 | 7 | 0 | 0 | 11 s | identical |
| `torsional` | 7 | 4 | 3 | 2 | 4,825 s | the eight earlier rows identical; one new row |
| `loop` | 5 | 2 | 3 | 2 | 309 s | identical |
| `ring` (its solar-disabled build took another 41 s) | 12 | 12 | 0 | 10 | 488 s | identical |

**The six accepted limitations** (FAIL on record; the values are those of the first formal run, bit for bit):

| Row | Measured | Gate (unchanged) |
|---|---|---|
| `wave.loop.order.plus` | 1.676 on the coarse mesh pair (1.895 on the fine pair) | ≥ 1.8 on both pairs |
| `wave.loop.order.minus` | 1.753 (1.832) | ≥ 1.8 on both pairs |
| `wave.fault.wrong_emf_sign` | the faulted run is refused, as it should be; the order without the fault is 1.676 | faulted run fails and the clean order is ≥ 1.8 |
| `wave.torsional.order` | 1.758 on the coarse pair (1.895 on the fine pair) | ≥ 1.8 on both pairs |
| `wave.fault.no_lever_arm` | faulted order 0.050; the order without the fault is 1.758 | faulted < 1.8 and clean ≥ 1.8 |
| `wave.torsional.angular_momentum` | 7.0e-3 of the exact amplitude (total at t = T, 256×512) | ≤ 1e-3 |

**The new row.** `wave.torsional.polar_regularity`: 0.290 against a gate of at most 1, PASS. It is the mean error of B_φ/R in the two cell columns next to each pole divided by its mean over the mesh, largest of the three meshes (0.290, 0.269 and 0.260 on 64×128, 128×256 and 256×512). The gate was set after these values were known, so the row is a regression guard for the correction of DECISIONS item 27 and not an independent verification.

**What the receipt means.**

- The stage A gate is met with six accepted limitations. The stage A code keeps the label EXPERIMENTAL (see [Capability labels](#capability-labels)).
- Second-order convergence of a smooth wave is not demonstrated on the coarsest mesh pair of the approved ladder (order 1.68 to 1.76 with the prescribed limiter; 1.83 to 1.90 on the next pair). Stage B must measure its convergence on its own grids and may not assume order 2.
- The total angular momentum of the torsional wave on 256×512 is in error by 0.70% of its net amplitude, against a gate of 0.1%.
- The two fault controls show that each fault is caught; their rows cannot pass while the clean order fails.

**Evidence.** The job directory holds `review.log`, `source-files.sha256`, the configure and build logs, one CTest log per group, and `build/results/{general,meridian}/current/{rows,receipt.txt}`. Derived files are in `test_output/axisymmetric_mhd/part2-stage-a/development-20261220/formal-checks/`: every row of the job (`meridian-rows-formal-3M5o3TCj.tsv`) and the comparison with the first formal run (`meridian-rows-vs-pc6z8c7c.txt`). The source of the job is archived (see [Changes since the first formal run](#changes-since-the-first-formal-run-18-december-2026-all-covered-by-the-current-formal-job)).

**A defect of the test wiring, found before this run and corrected** (`cmake/AmhdTests.cmake`; DECISIONS item 29). The ring test was meant to require the reference ladder as a CTest fixture. The condition could not see the ladder tests, which belong to another directory, so the requirement was never set: `ctest -L meridian` alone in a fresh build tree left nine ring rows SKIP (development build 7). Neither formal run was affected, because the stage A script runs the ladder before the group. The requirement is now set, and this run exercised it: the group started the four ladder runs itself (4, 31, 252, 67 s for 256, 512, 1024 cells per r0 and the larger domain) and the ring test passed after them. No row, gate or value changed.

### Formal stage A run (20 December 2026)

*This is the first formal run. The second run above is the current evidence; this section is kept as the record of the six failures before the owner's decision.*

The first formal run of stage A was made with `tests/run_stage_a.sh` on the source as it was before DECISIONS item 29. **Its receipt is FAIL: 71 rows PASS and 6 FAIL of the 77 named rows.** No row is ERROR or SKIP. No gate, row or test was changed because of a result, and the six rows are reported as FAIL.

- **Job:** `test_output/axisymmetric_mhd/amhd-stage-a.pc6z8c7c/`, 04:17:21 to 06:01:46 CST.
- **Command:** `taskset -c 30,31 sh src/axisymmetric_mhd/tests/run_stage_a.sh`, from the AMPS root (two CTest jobs).
- **Identity:**
  - revision `1dfd438956573b8a6c1a6e4e0f576d3069299258`; the library is untracked;
  - library code digest `d3aaebe90af1a2b94a6ac2a44158c55f12855256901cd27bccddf70e12f89f9b` (167 non-Markdown files; the same list as the part-1 job `amhd-review.Q7wTbphR`);
  - inventory `tests/expected/meridian.txt`, SHA-256 `9f21c614…08c5a2`, unchanged since the approval;
  - g++ 9.4.0, CMake 3.16.3, Release, `-DAMHD_SOLAR=ON -DAMHD_MPI=OFF`, serial; the build has 0 warnings.

| Step | CTest | Result |
|---|---|---|
| `reference` (planar Lagrangian code, cylindrical ring code, geometry oracle) | 33 of 33 | pass |
| `reference-ladder` | 17 of 17 | pass. The four ring reference files are identical to those of 19 December except the two header lines that hold the command and the wall time |
| `archive` | 10 of 10 | pass (outside the receipt groups) |
| `general` (part 1) | 14 of 14 | RECEIPT PASS; 38 rows PASS |
| `run2d` (supporting; no inventory, no receipt) | 5 of 5 | 196 checks: PASS 196, FAIL 0, ERROR 0, SKIP 0 |
| `meridian` | 6 of 9 | **RECEIPT FAIL**, 6 problems. 91 rows: PASS 71, FAIL 6, ERROR 0, SKIP 0, DIAGNOSTIC 14 |

The three CTest failures of `meridian` are `meridian.loop` and `meridian.torsional`, which exit non-zero because they wrote FAIL rows, and `meridian.receipt`, which lists those rows. Each of the six is a FAIL in the sense of the status rules: the capability exists, the test ran to its end, and the criterion was not met.

| Family | Named rows | PASS | FAIL | Diagnostic rows | Wall time | Against the development rows |
|---|---:|---:|---:|---:|---:|---|
| `kernel` | 24 | 24 | 0 | 0 | 197 s | identical to the fifth build: status, binary64 value, gate and location of every row |
| `solver` | 23 | 23 | 0 | 0 | 0.4 s | identical |
| `balance` | 7 | 7 | 0 | 0 | 11 s | identical |
| `torsional` | 6 | 3 | 3 | 2 | 4,841 s | first full run of the family on the final source; see below |
| `loop` | 5 | 2 | 3 | 2 | 309 s | identical |
| `ring` (its solar-disabled build took another 41 s) | 12 | 12 | 0 | 10 | 495 s | identical |

**The six failing rows.**

| Row | Measured | Gate | Kind |
|---|---|---|---|
| `wave.loop.order.plus` | 1.676 on the coarse mesh pair (1.895 on the fine pair) | ≥ 1.8 on both pairs | order on the coarsest pair |
| `wave.loop.order.minus` | 1.753 (1.832) | ≥ 1.8 on both pairs | order on the coarsest pair |
| `wave.fault.wrong_emf_sign` | the faulted run is refused, as it should be; the order without the fault is 1.676 | faulted run fails and the clean order is ≥ 1.8 | follows `wave.loop.order.plus` |
| `wave.torsional.order` | 1.758 on the coarse pair (1.895 on the fine pair) | ≥ 1.8 on both pairs | order on the coarsest pair |
| `wave.fault.no_lever_arm` | faulted order 0.050; the order without the fault is 1.758 | faulted < 1.8 and clean ≥ 1.8 | follows `wave.torsional.order` |
| `wave.torsional.angular_momentum` | 7.0e-3 of the exact amplitude (total at t = T, 256×512) | ≤ 1e-3 | truncation error of the mesh; second-order convergence measured |

The causes are those found in the development runs and described under [First runs under the approved gates](#first-runs-under-the-approved-gates-20-december-2026-development-results): the monotonized-central limiter that the proposal prescribes holds the coarsest pair below 1.8 (without it the order is 2.0 to 2.1; one level finer the loop reads 1.99 and 2.00, and the torsional wave was not measured there). The angular-momentum error is the truncation error of the 256×512 mesh, converging with order 1.98, measured against a net amplitude that is 0.29% of the gross content. No defect of the update was found behind any of the six.

**Torsional-wave family on the final source.** This is the first full run after DECISIONS items 26 and 27; the second column is the full run on the second development build, before them.

| Row | Formal run | Second development build | Gate | Status |
|---|---|---|---|---|
| `wave.torsional.order` | 1.7579 on the coarse pair; 1.8953 on the fine pair | 1.7584; 1.895 | ≥ 1.8 on both pairs | **FAIL** |
| `wave.torsional.nonlinear_contamination` | 8.7e-6 of the discretization error | 9.2e-6 | ≤ 0.1 | PASS |
| `wave.torsional.angular_momentum` | 6.998e-3 of the exact amplitude | 7.003e-3 | ≤ 1e-3 | **FAIL** |
| `wave.torsional.ledger` | 8.0e-17 | 6.2e-17 | ≤ 1e-10 | PASS |
| `wave.torsional.ct_drift` | 1.07e-14 (§11 measure of item 26); 7.3e-15 of the mesh scale | 1.2e-14 (earlier measure); 6.2e-15 | ≤ 1e-12; ≤ 1e-10 | PASS |
| `wave.fault.no_lever_arm` | faulted order 0.050 (errors 0.488, 0.471); order without the fault 1.758 | 0.099 (0.501, 0.467); 1.758 | faulted < 1.8 and clean ≥ 1.8 | **FAIL** (dependent) |

- Errors 1.469e-2, 4.343e-3 and 1.167e-3 on the three meshes; fitted amplitude 0.9894, 0.9989 and 0.9999; phase lead 1.1e-2, 3.9e-3 and 1.1e-3 rad. Halving the time step on 128×256 changes the error by 0.42% (diagnostic rows).
- **The polar record is now flat.** The polar error ratio of `wave.torsional.order` (no vote), which exposed the lever defect, reads 0.29, 0.27 and 0.26 on the three meshes. Before DECISIONS item 27 it rose from 7 to 20 to 58.
- The runs without the fault took 14,224 steps with no rejected attempt and no HLL substitute.
- The fault row took 2,165 of the 4,841 s.

**What the receipt meant.** After this run stage A was not qualified. Under DECISIONS item 21 a change of any gate or row needs a versioned decision, and none was made by the implementer. The owner then decided: the six rows stay FAIL and are accepted limitations (DECISIONS item 29).

**Evidence.** The job directory holds `review.log`, `source-files.sha256`, the configure and build logs, one CTest log per group, and `build/results/{general,meridian}/current/{rows,receipt.txt}`. Derived files are in `test_output/axisymmetric_mhd/part2-stage-a/development-20261220/formal-checks/`: every formal row (`meridian-rows-formal.tsv`), the comparison with the development rows (`meridian-rows-vs-development.txt`) and the two comparison scripts. The source of the job is archived (see [Changes since the first formal run](#changes-since-the-first-formal-run-18-december-2026-all-covered-by-the-current-formal-job)).

### Resolution study (term 3) — DIAGNOSTIC, no vote

Evidence: `test_output/axisymmetric_mhd/part2-resolution-study-20261218/` (`README.txt`, `results/`, `SHA256SUMS`).

- **Question.** How large is the local error behind a smoothly driven shock at the radial cell sizes of the cap grids?
- **Method.** Planar piston with the cap driver's numbers (ambient sound speed 206 km/s, piston 1,400 km/s, sin² rise of 1,800 s), scheme `hlld2`, against the independent Lagrangian reference at 3,600, 7,200 and 10,800 s. Regions, exclusion band and bins were fixed before any candidate output was read. All meshes and times are reported.

Largest relative density error, in percent of the local reference density, by distance from the piston as a fraction of the sheath (10,800 s):

| Cell (Mm) | First 2% | 2–10% | 10–30% | 30–85% | 85–95% |
|---|---|---|---|---|---|
| 326.4 | – | 10 | 8–9 | 1–5 | 5 |
| 163.2 | 15 | 13 | 1–10 | 2 | 3 |
| 81.6 | 14 | 11–12 | 1 | 1–2 | 3 |
| 40.8 | 12 | 2–6 | 1–2 | 0.4–0.8 | 3 |
| 20.4 | 10 | 1–2 | 0.3–0.5 | 0.3–0.4 | 1 |
| 10.2 | 6.5 | 0.4–0.6 | 0.3 | 0.25 | 0.5 |
| 5.1 | 2.4 | 0.1 | 0.25 | 0.25 | 0.3 |

Findings:

- The error is set by the cell size and by the distance from the piston in metres. It does not depend on the number of cells across the sheath: the rows are the same at the three times while the sheath grows from 1.2 to 4.7 Gm.
- A dense layer forms at the piston during the rise (16 times the upstream density at the piston, 3.9 on the plateau). It is the worst resolved part on every mesh.
- The front position error is 0.2 to 0.6 of a cell on every scored mesh.
- At 3,600 s the 326.4 and 163.2 Mm meshes cannot be scored: no front can be located.
- Errors below about 0.25% are not resolved by this study. The temporal uncertainty of the reference was measured at 3,600 s only.

What it means for the cap (the implementer's interpretation):

- The cap grids have radial cells proportional to radius. Near the shock they are 94 to 260 Mm on 256×64, 47 to 130 Mm on 512×128 and 23 to 65 Mm on 1,024×256. The rows that apply are therefore 20 to 330 Mm.
- On that reading the layer next to the driver would not be converged on any of the three grids, and the coarsest grid would carry errors near 10% over the inner part of the sheath.
- The proxy is planar, uses a rigid piston and a grid that moves with the piston. A static spherical grid adds numerical diffusion that the study does not contain. It is a first estimate and does not replace the §16 uncertainty study.

### What exists in the source

| Piece | Files | State |
|---|---|---|
| Diagnostic role `resolution-study` | `tests/piston.cpp` | Used for the study above. With the §9.3 parameters it reproduces the frozen values exactly |
| Constrained-transport coefficients of the face solvers | `include/amps_mhd/face_solver.hpp`, `include/amps_mhd/riemann.hpp`, `src/face_solver.cpp`, `src/riemann.cpp`, `src/solvers/hlld.cpp`, `tests/test_uct.cpp` | Row `uct` of the `general` and `bounded` groups: PASS in all four formal jobs of 20 December 2026 (41 checks) |
| Meridian mesh (spherical rings; Cartesian slab as a verification device) | `include/amps_mhd/meridian_mesh.hpp`, `src/meridian_mesh.cpp` | Tested against the independent geometry oracle: 17 kernel rows inside the proposed gates (development result) |
| Staggered fluxes and Faraday update | `include/amps_mhd/meridian_induction.hpp`, `src/meridian_induction.cpp` | 7 kernel rows inside the proposed gates (development result) |
| Two-dimensional update: recovery, limited reconstruction, face solves, shared edge voltage, geometric sources, SSP-RK2 with atomic rejection, boundaries (axis, exterior, copy, periodic), ledger, equilibrium-preserving and kinematic modes, eight fault controls, test hook for forced rejection | `include/amps_mhd/meridian_solver.hpp`, `src/meridian_solver.cpp` | Compiles with the project flags, 0 warnings. First tested on 20 December 2026 (see below). One change since: the ledger scale (DECISIONS item 25). Its choices are DECISIONS item 22 |
| Restart (C5): in-memory record, byte format with digest, file write by rename | `include/amps_mhd/meridian_restart.hpp`, `src/meridian_restart.cpp`, `Snapshot()`/`Restore()` in the solver | Compiles. Byte format checked without a solver object: round trip bitwise, 1815 of 1815 single-bit-damaged copies refused, 260 of 260 truncations refused. The two replay rows ran on 20 December: bitwise identical (see below) |
| Problem packs `axial_wave` (rest gas, uniform axial field, torsional wave, flux loop) and `magnetic_ring` (profile `magnetic-ring-1`) | `problems/meridian/` | Compile. Point functions compared with the formulas written independently in the tests: agreement to rounding (wave, loop) |
| Independent geometry and quadrature oracle | `reference/geometry/` (separate agent; integrated and re-run by the implementer) | Built in the library; its own 6 tests pass in the development build of 19 December |
| Independent cylindrical ring reference | `reference/cylindrical/` (separate agent; integrated and re-run by the implementer) | Built in the library. Refinement ladder re-run in the development build: 7 of 7 tests pass (586 s). The four result files are identical to the agent's evidence files except for the two header lines that hold the command and the wall time |
| Portable archive `amhd-series-1`: format codec, read-only reader, transactional writer, `amhd-inspect` | `archive/` (24 files; own `README.md`; separate agent) | Built inside the library with the project flags, 0 warnings. Its own tests, label `archive`: 10 of 10 pass in both formal stage A jobs. These tests are outside the receipt groups. **The solver does not write the archive yet.** Its key names, unit spellings and the `--expected-digest` requirement of `amhd-inspect` are the writer's choices and await the owner's review (`archive/README.md`) |
| Two-dimensional path of `amhd-run`: deck keys of the spherical mesh and of the five stage A problems, outputs, stop and resume, restart payload `amhd-restart-1` as a sealed archive bundle, manifest with the class of the initial data (term 5) in both paths | `apps/run.cpp`, `apps/run_meridian.cpp`, `apps/run_shared.hpp`, `include/amps_mhd/meridian_output.hpp`, `src/meridian_output.cpp`, `tests/test_run_meridian.cpp`, `examples/magnetic-ring-1.in`, `examples/meridian-magnetic-ring.in`, `examples/meridian-torsional-wave.in` (separate agent; reviewed by another; read, built and run by the implementer) | 197 checks pass (label `run2d`, outside every receipt group); see below |
| Kernel tests: geometry and induction (24 rows) | `tests/test_meridian_kernel.cpp` | Run; see below |
| Solver tests: constant state, one-dimensional limits, four-state corner, degeneracy replay, faults, rejection, restart, tags (23 rows) | `tests/test_meridian_solver.cpp`, `tests/support/row_writer.hpp` | Run on 20 December; see below |
| Evolution tests: balance (7 rows), torsional wave (6 rows and 2 diagnostics), flux loop (5 rows and 2 diagnostics), magnetic ring (12 rows and trend diagnostics) | `tests/test_meridian_runs.cpp`, `tests/ring_solar_off_digest.sh` | Balance run on 20 December; the others as listed below |

**Not yet implemented in stage A** (owed; none is claimed): writing the series archive `amhd-series-1` from the solver. The schema requires the per-cell records `region`, `valid` and `flags`, which the stage A solver does not produce; no value is invented. DECISIONS item 30 (approved on 20 December 2026) places the archive writing in stage B (choice f); it is not written yet. **Does not apply** (the owner's decision, DECISIONS item 29): the record of the provisional against the staggered magnetic energy (§6), because the scheme has no provisional cell field; the energy line of the ledger stands in its place. The E4 fault "skip one energy correction or count gravity twice" is moved to stage B (DECISIONS item 21, amendment 6).

### Checks run before the approval (19 December 2026; development results, nothing scored)

All of these ran on the development build of 19 December 2026 (g++ 9.4.0, `-O3 -Wall -Wextra -Werror -pedantic -fno-fast-math -ffp-contract=off`, serial). None is a formal result, and the kernel values are judged against gates that were not yet approved on that day. Evidence: `test_output/axisymmetric_mhd/part2-stage-a/development-20261219/` (rows, logs, reference files, probe sources and outputs, source digests).

| Check | Result |
|---|---|
| Kernel rows `mesh.*` (17) and `induction.*` (7), `tests/test_meridian_kernel.cpp` | 24 of 24 measured inside the proposed gates. Largest value relative to its gate: 0.26 (`induction.stokes_arbitrary_voltages`, 2.6e-16 against 1e-15). Geometry against the oracle ≤ 1.3e-15 (gate 1e-12); mirror symmetry 1.1e-13 (gate 1e-12); initial flux imbalance 1.1e-16 (gate 1e-13); axis values exactly zero |
| Group receipt of `meridian` | FAIL on 19 December, as intended: 53 named rows and 3 diagnostic prefixes were missing because the solver tests were not run before the approval |
| Cylindrical reference, refinement ladder (256, 512, 1024 cells per r0 and a larger domain) | 7 of 7 tests pass. Recomputed by an independent script and again by the test's own reader: 512 against 1024 differs by ≤ 1.3e-6 of each perturbation norm (requirement < 1e-2); the domain change is ≤ 2.2e-12 (requirement < 1e-3). Flank energies: inner +9.886e-3 J, outer +1.0755e-2 J along the normals away from the ring |
| References inside `tests/test_meridian_solver.cpp`, checked against the planar face kernel without a two-dimensional solver object | Corner composition reduces to the planar face flux in both one-dimensional limits: ≤ 4.0e-15 of the flux unit (4,000 draws, about 260 with an HLL substitute). Physical flux ≤ 5.7e-15; two-wave coefficients ≤ 1.4e-15 |
| References inside `tests/test_meridian_runs.cpp`, checked without a solver object | Exact torsional cell integrals: quadrature error ≤ 7e-16. Wave and loop formulas against the packs: ≤ 4e-16. Loop support stays inside the shell and vanishes on the axis; peak field 1.4e-3 B_z. Bin remap on an analytic Gaussian disturbance: ≤ 3.7e-4 of the norm on 512×1024. Flank integral on a uniform flow: 4e-7. Cell-mean formulas against the mesh routines: ≤ 9.5e-16 |
| Planar-kernel fallback probe (random states, `SolveFace` only) | `hlld` falls back to `hll` on 7% to 35% of random pairs as the velocity amplitude grows from 0.8 to 4 velocity units (u0 = sqrt(p0/rho0)), almost all `nonpositive_star`; no error. The four-state corner row therefore meets both regular and fallback corners |
| Part-1 `general` group after the stage A changes | 14 of 14 tests, receipt PASS, 38 rows PASS |
| Hygiene | No trailing whitespace; no AMPS placeholder token (row `no_amps_placeholders` PASS); the proposal file is unchanged (SHA-256 `f61e8633…`); `reference/` includes nothing from the solver, the packs, the analysis, the tests or the archive |

One defect of a test was found and corrected by these checks before the test was frozen: the first form of the cell-mean formula in `tests/test_meridian_runs.cpp` lost up to four digits next to the poles through cancellation (1.3e-11 on 256×512); it is now written without cancellation. One design gap of the solver was found while writing the corner test: an edge that touches a fallback face used two-wave coefficients with the faces' own upwinded velocities; it is now a complete two-wave stencil (DECISIONS item 22, choice i).

### First runs under the approved gates (20 December 2026; development results)

These are the first executions of the tests that drive the two-dimensional solver. They are development results on development builds, kept as the record of how the failures were found and of the three production changes. The formal run was made afterwards on the final source; its results are under [Formal stage A run](#formal-stage-a-run-20-december-2026) and agree with the last development values.

- **Build.** g++ 9.4.0, Release, `-DAMHD_SOLAR=ON -DAMHD_MPI=OFF`, serial, 0 warnings. Source revision `1dfd438`, with the uncommitted library tree hashed file by file.
- **Evidence.** `test_output/axisymmetric_mhd/part2-stage-a/development-20261220/`: `toolchain.txt`, the two source hash lists, both build trees, `logs/`, the rows of the first run (`results-dev/`) and of the later builds (`results-dev2/` to `results-dev5/`), the sources before each of the three production changes (`source-before-ledger-fix/`, `source-before-drift-fix/`, `source-before-lever-fix/`), and the diagnostic copies (`probes/`, `probes/v5/`).

| Family | Rows | First build (00:30 to 00:35 CST) | Later builds (second: item 25; fourth: item 26; fifth: item 27, the current source) |
|---|---|---|---|
| `kernel` (mesh, induction) | 24 | 24 PASS | 24 PASS (fourth and fifth builds) |
| `solver` | 23 | 21 PASS, **2 FAIL** | 23 PASS (second to fifth builds) |
| `balance` | 7 | 6 PASS, **1 FAIL** | 7 PASS (second to fifth builds) |
| `torsional` | 6, and 2 diagnostics | not run | second build (before items 26 and 27): 3 PASS, **3 FAIL** (108 min; 00:44 to 02:32 CST). On the current source the full family was first run by the formal job (3 PASS, **3 FAIL**; 81 min); a two-mesh check on the fifth build had reproduced the order and the angular-momentum error |
| `loop` | 5, and 2 diagnostics | not run | second build: 1 PASS, **4 FAIL**; fourth build, after DECISIONS item 26: 2 PASS, **3 FAIL**; fifth build: the same, every value identical |
| `ring` | 12, and trend diagnostics | not run | fourth build: **12 PASS** (13 min; 02:02 to 02:15 CST); fifth build: 12 PASS, every value identical |

**The three failures of the first run** were `degeneracy.meridian.pole`, `degeneracy.meridian.equator` and `balance.axial_field_preserving.ct_drift`.

- Each is a composite row. Its other parts were met: flux imbalance 5.3 × 10⁻¹⁶, 5.8 × 10⁻¹⁶ and 1.0 × 10⁻¹⁶ against 10⁻¹²; no branch mismatch; every step admissible.
- The part that failed was ledger closure: 4.9 × 10⁻³, 8.0 × 10⁻² and 5.2 × 10⁻⁴ against 10⁻¹⁰.
- **First failing invariant:** the ledger lines of quantities whose operands cancel by symmetry. These were the polar momentum (72 lines in the degeneracy cases, and the balance run) and the axial angular momentum of the equatorial wedge (12 lines).
- **Cause: the ledger's own scale, not the update.** The gate reads "within 1e-10 of the summed absolute operands". The solver divided by the absolute values of the net totals and of each step's net increment, which for these lines are rounding residues.
  - In all 84 lines the residual is between 2 × 10⁻¹⁹ and 3.8 × 10⁻¹⁵ of the operands that were summed.
  - Example: balance run, polar momentum: residual 3.4 × 10⁻¹⁷ on a scale of 6.5 × 10⁻¹⁴. The radial momentum of the same run has a scale of 6.3 × 10².
- **Classification:** FAIL of the three rows as first run. The cause is a production defect in a diagnostic (the ledger scale); no defect of the update was found.
- **Fix** (DECISIONS item 25): the scale is now the sum of the absolute operands. No gate, row or test was changed.
  - Of the 30 solver and balance rows, 27 measured values are bit-for-bit identical before and after. The three that differ are the ledger-scaled ones: `fault.reversed_face` (1.349 × 10⁻³ before, 1.325 × 10⁻³ after, still far above 10⁻¹⁰), `balance.constant_pressure.ledger` (3.9 × 10⁻¹⁵ before, 1.2 × 10⁻¹⁶ after) and the closure inside the three rows.
  - Closure of the three rows after the fix: 9.4 × 10⁻¹⁷, 7.0 × 10⁻¹⁷ and 4.5 × 10⁻¹⁷.
- **This change followed a failing row.** It is recorded for the owner's review, with the first-run rows kept as they were.

**Flux-loop family** (first run on the second build; rerun on the fourth).

- **`wave.loop.order.plus` and `.minus`: FAIL, and they stay FAIL.** Order on the coarse mesh pair 1.676 and 1.753 against the required 1.8; on the fine pair 1.895 and 1.832. The proposal requires both pairs.
  - The error is spatial (halving the time step changes it by 0.16%) and sits inside the loop, not at the axis (0.2% of it within two cell rows of a pole).
  - Diagnostic variant with the slope limiter switched off (not production; `probes/probe_loop_unlimited.out`): order 2.00 and 2.02 (plus), 2.08 and 2.10 (minus). The update is second-order; the monotonized-central limiter that the proposal prescribes holds the coarse pair below 1.8.
  - One mesh level beyond the approved ladder (256×512 → 512×1024; production solver, diagnostic, `probes/probe_loop_fine.out`): order 1.986 (plus) and 2.001 (minus), errors 6.98e-4 and 7.09e-4. With the limiter the order reaches 2 as the mesh is refined.
  - No gate is changed. **This needs the owner's decision** (accept as a limitation, move the ladder one level finer, or change the method).
- **`wave.fault.wrong_emf_sign`: FAIL only as a consequence.** The faulted run is refused by the solver; the row also requires the clean order to pass.
- **`wave.loop.ct_drift`: FAIL on the second build (measured 1), PASS on the fourth (1.28e-15).** The tests gated the local fraction, which v3 §11 asks only to report; the drift is now measured against the §11 local scale, with an explicit rule for binary64 underflow (DECISIONS item 26, for the owner's review).
- **`wave.fault.independent_cell_field`: PASS** (1.80 against 1e-12; clean runs consistent to 9.4e-16).
- **Helper work, not yet reviewed or accepted:** the two-dimensional path of `amhd-run` with restart bundles and the manifest entry for the initial-data class (new files `apps/run_meridian.cpp`, `apps/run_shared.hpp`, `src/meridian_output.cpp`, `include/amps_mhd/meridian_output.hpp`, `tests/test_run_meridian.cpp`, two example decks; `apps/run.cpp` changed). Its own 117 checks pass. The series archive is **not** written from the solver: the archive format requires per-cell `region`, `valid` and `flags` records and header values that stage A does not produce, and none was invented.

**Torsional-wave family** (first run, on the second build; its drift row therefore uses the earlier measure).

| Row | Measured | Gate | Status |
|---|---|---|---|
| `wave.torsional.order` | 1.758 on the coarse pair; 1.895 on the fine pair | ≥ 1.8 on both pairs | **FAIL** |
| `wave.torsional.nonlinear_contamination` | 9.2e-6 of the discretization error | ≤ 0.1 | PASS |
| `wave.torsional.angular_momentum` | 7.0e-3 of the exact amplitude (total at t = T, 256×512) | ≤ 1e-3 | **FAIL** |
| `wave.torsional.ledger` | 6.2e-17 | ≤ 1e-10 | PASS |
| `wave.torsional.ct_drift` | 1.2e-14; 6.2e-15 of the mesh scale | ≤ 1e-12; ≤ 1e-10 | PASS |
| `wave.fault.no_lever_arm` | faulted order 0.099 (errors 0.501, 0.467); order without the fault 1.758 | faulted < 1.8 and clean ≥ 1.8 | **FAIL** (dependent) |

- Errors 1.473e-2, 4.354e-3 and 1.170e-3 on the three meshes; fitted amplitude 0.9894, 0.9989 and 0.9999; phase lead 1.1e-2, 3.9e-3 and 1.1e-3 rad. Halving the time step on 128×256 changes the error by 0.4% (diagnostic rows).
- **`wave.torsional.order`: FAIL, and it stays FAIL.** The cause is the same as for the flux loop. Diagnostic variant with the slope limiter switched off (not production; `probes/probe_torsional_unlimited.out`): errors 9.645e-3 and 2.419e-3, order 1.995 on the coarse pair, against 1.758 with the limiter.
- **`wave.torsional.angular_momentum`: FAIL, and it stays FAIL.** The cause is the size of the truncation error on this mesh, not a defect that was found.
  - The error of the total angular momentum at t = T is 10.9% of the exact amplitude on 64×128, 2.76% on 128×256 and 0.70% on 256×512: order 1.98 on both pairs (`probes/probe_torsional.out` and the row).
  - The limiter is not the cause: without it the same values are 13.5% and 3.3%.
  - The total and the time-integrated boundary torque have the same error; the ledger closes, and the initial total is exact.
  - At this rate the gate of 0.1% needs a mesh about 2.7 times finer in each direction. The gate is the implementer's reading of "independent smooth boundary quadrature within 0.1%" (v3 §11), approved with item 21.
  - The scale of that reading is small by cancellation. An independent quadrature (`probes/torsional_scales.py`; no library code) reproduces the test's exact values (net amplitude 4.83773e-2, start value −2.41887e-2) and gives:
    - the gross angular-momentum content ∫|ρ R v_φ| dV = 16.53 per unit amplitude;
    - the unsigned boundary torque integrated over one period = 17.00;
    - so the net amplitude is 0.29% of either, and the measured error is 2.0e-5 of the gross scale.
  - **This needs the owner's decision.** No gate is changed.
- **`wave.fault.no_lever_arm`: FAIL, dependent.** The fault trips its check (the faulted run does not converge: order 0.099). The row also requires the run without the fault to meet the order gate on the same pair, and that order is 1.758. It follows `wave.torsional.order`.
  - This row took 46 of the 108 minutes. The cause is the fault, not a hang (`probes/probe_fault.out`): without the lever arm the cells next to the axis spin up, the pressure there falls from 1.35 Pa to 0.0024 Pa, and the step control rejects and halves 2.6 attempts for every accepted step (64×128: 3144 accepted steps against 508 without the fault).
  - With the §11 measure of item 26 the run without the fault reads a flux drift of 4.8e-15 on 64×128 (fourth build; gate 1e-12). The formal run repeated the full family on the current source: the faulted order is 0.050 and the row took 36 minutes.
- **A defect next to the polar axis, found through an unscored record and corrected** (DECISIONS item 27, accepted by the owner).
  - *The record.* The polar error ratio of `wave.torsional.order` (no vote) rose from 7 to 20 to 58 on this run.
  - *What it meant* (`probes/probe_polar.out`). In the one cell column that touches each pole the error of B_φ/R stayed at 14% of the wave amplitude on every mesh (25% in the worst cell); the second column carried about 1.5%. The limiter is not involved. The order rows cannot see it, because these columns hold almost no toroidal flux.
  - *Cause.* Face states multiplied ω = v_φ/R and β = B_φ/R by the area-mean lever arm ⟨R⟩. The angular-momentum flux needs ⟨R²⟩ and the toroidal induction flux needs the mean of R along the face's meridian trace. In the first column the two fluxes were 8/9 and 4/3 of their exact values, so a torsional wave ran 8.9% too fast there at any resolution (`probes/lever_moments.out`, independent arithmetic).
  - *Fix.* Four new mesh measures; the solver uses the root-mean-square lever arm for the face state and the angular-momentum flux, and the line mean for the induction flux, on both face families.
  - *After the fix* (fifth build, production code; `probes/v5/`):

    | Mesh | Error of B_φ/R in the pole column, before | After | Mesh mean, after |
    |---|---|---|---|
    | 32×64 | 14.3% | 0.79% | 3.1% |
    | 64×128 | 13.8% | 0.23% | 0.98% |
    | 128×256 | 13.8% | 0.064% | 0.28% |

  - *No failing row changes.* On the two coarser meshes the order is 1.758 before and after, and the error of the total angular momentum at t = T is 2.757% before and 2.755% after (128×256).
  - *Runs without toroidal components are unchanged bit for bit:* the loop and ring families and all solver, balance and kernel rows read identical values on the fourth and fifth builds.
  - *Guarded since DECISIONS item 29* by the scored row `wave.torsional.polar_regularity` (gate at most 1; 0.29 in the current formal run). Before that decision the inventory had no such row.
- **The poloidal operator was checked the same way and shows no such defect** (`probes/v5/probe_axial.out`; uniform axial field, residual cell by cell).
  - In the pole column the local force residual is 1.2e-2, 6.0e-3, 3.0e-3 and 1.5e-3 of P/r0 on 32×64 to 256×512: it halves with each refinement.
  - At a fixed number of cells from the axis it behaves like h/j, which is second order at a fixed angle. The summed measure of the scored row falls by 4 per refinement (5.0e-4 to 8.0e-6).

**Magnetic-ring family** (fourth build; first run of this family): 12 of 12 rows PASS.

| Row | Measured | Gate |
|---|---|---|
| `ring.reference_qualified` (the independent cylindrical calculation: 512 against 1024 cells per r0) | 1.3e-6 of the perturbation norm | < 0.01 |
| `ring.512x1024.pressure` | 0.0037 | < 0.03 |
| `ring.512x1024.momentum_R`, `.momentum_z` | 0.0031, 0.0034 | < 0.03 |
| `ring.512x1024.B_R`, `.B_z` | 0.0041, 0.0022 | < 0.03 |
| `ring.flank_energy_flux.inner`, `.outer` (nonzero, reference sign) | +9.87e-3 J, +1.075e-2 J (reference +9.886e-3, +1.0755e-2) | sign and nonzero |
| `ring.mutant_radial_only` (must miss a gate) | 3.68 | ≥ 0.03 |
| `ring.ledger` | 5.2e-17 | ≤ 1e-10 |
| `ring.ct_drift` | 4.3e-15 (§11 measure, item 26) | ≤ 1e-12 |
| `ring.solar_disabled_build` | 0 differing digests | = 0 |

- Trend (diagnostic): the pressure difference falls from 7.0% (128×256) to 1.6% (256×512) to 0.37% (512×1024); the other four quantities behave alike.
- The reference files are those of the development build of 19 December (`development-20261219/ladder_*.txt`). The reference code is byte-identical to that build (file hashes compared), and the formal run recomputed them: the four files are identical except the two header lines with the command and the wall time.

**Second build, selected values:**

| Row | Measured | Gate |
|---|---|---|
| `edge.constant_state` | 1.9e-15 | ≤ 1e-12 |
| `edge.limit_x.*`, `edge.limit_y.*` (8 rows: two solvers, two orders) | ≤ 3.7e-15 | ≤ 1e-12 |
| `limit.fluid_rates_x`, `limit.fluid_rates_y` | 3.1e-14 | ≤ 1e-12 |
| `edge.four_state_corner.hll`, `.hlld` | 1.4e-14, 6.5e-15 | ≤ 1e-12 |
| `degeneracy.meridian.pole`, `.equator` | 5.3e-16, 5.8e-16 | ≤ 1e-12 |
| `fault.reversed_face`, `fault.doubled_edge` (must exceed) | 1.3e-3, 9.8e-4 | > 1e-10 |
| `rejection.parent_unchanged`; `rejection.halvings_bounded` | 0; 8 | = 0; ≤ 8 |
| `restart.bitwise_replay`, `restart.after_rejection` | 0, 0 | = 0 |
| `tag.bounds`; `tag.inert_unchanged` | 4.1e-19; 0 | ≤ 1e-13; = 0 |
| `balance.constant_pressure`; `.ledger` | 3.8e-14; 1.2e-16 | ≤ 1e-10 |
| `balance.axial_field_preserving`; `.ct_drift` | 0; 1.0e-16 | ≤ 1e-10; ≤ 1e-12 |
| `balance.axial_field_residual_order` | 1.979 | ≥ 1.8 |
| `balance.fault.omit_curvature` (must exceed) | 2.16 | > 1e-10 |
| `balance.fault.omit_tension` (order must be lost) | −8.3e-4 | < 1.8 |

### Two-dimensional run path of `amhd-run` (20 December 2026; development results, outside every receipt group)

`amhd-run` now runs the five stage A problems on the spherical-meridian mesh (MANUAL §11.11). The label `run2d` has no inventory and no receipt: nothing here is a qualification result.

**How it was made and checked.** A helper process wrote the code and its tests. A second, separate process reviewed them without the first one's reasoning and found six defects and three probable ones. Seven were fixed in the code. Two are stated as limits: the piston-ramp rule, which is the owner's to set, and the reach of "bit for bit" at a resume (both below). The implementer read the code, built the whole library and ran the checks below.

| Check | Result | Evidence |
|---|---|---|
| Clean build of the whole library (`build6`) | exit 0, no warning | `logs/build6.log` |
| `ctest -L '^run2d$'` | 5 of 5 tests; 196 checks: PASS 196, FAIL 0, ERROR 0, SKIP 0 (deck 50, manifest 21, restart 90, payload 30, examples 5) | `logs/ctest6-run2d-verbose.log` |
| The same after DECISIONS item 29 (`build7`) | 5 of 5 tests; 197 checks: PASS 197, FAIL 0, ERROR 0, SKIP 0 (deck 50, manifest 22, restart 90, payload 30, examples 5). The new check requires the manifest schema token | `logs/ctest7-run2d-verbose.log` |
| `ctest -L '^general$'` (part 1) | 14 of 14 tests | `logs/ctest6-general.log` |
| `ctest -N -L meridian` | the nine tests of the stage A group; no `run2d` test | `logs/ctest6-list-meridian.log` |
| Supporting step of the first formal stage A job | 5 of 5 tests; 196 checks: PASS 196, FAIL 0, ERROR 0, SKIP 0 | `amhd-stage-a.pc6z8c7c/build/ctest-run2d.log` |
| Supporting step of the current formal stage A job (the present source) | 5 of 5 tests; 197 checks: PASS 197, FAIL 0, ERROR 0, SKIP 0 | `amhd-stage-a.3M5o3TCj/build/ctest-run2d.log` |
| Planar outputs against the program of the formal part-1 job `amhd-review.wem0CIe6`, three example decks | every file except the manifest is byte-identical (5, 5 and 7 files) | `verify-run2d/planar-regression.log` |
| Stop after one output and resume (ring, 32×64) | the later records and the last bundle identity are identical to the whole run | `verify-run2d/spot-checks.log` |
| Refusals: existing output directory; output directory inside the bundle; wrong identity; changed deck; 2⁴⁰ cells; planar deck with a restart option | exit 3, 2, 2, 2, 2, 2; nothing left behind; the bundle stays readable | the same file |
| A refused evolution (`cfl=1`, `max_halvings=0`) | exit 1; the record is written with `resumable=false`; a resume from it is refused (exit 2) | the same file |
| 58 deliberately broken copies of the driver, one change each | 58 of 58 caught by checks that belong to the change; the unchanged copy passes. Run by the helper; the implementer read the result file and did not repeat it. The program has the same SHA-256 as the implementer's build | `agent-run2d/mut2/results-build2.tsv` |

Evidence root: `test_output/axisymmetric_mhd/part2-stage-a/development-20261220/`.

**What the manifest now records** (term 5 of DECISIONS item 20), in both paths: `initial_data_contain_shock_jump` and `limitation_label`. The three planar example decks read `true` (Brio–Wu, fast shock) and `unclassified` (ramped piston; see the next paragraph). Every stage A pack answers `false`.

**Every piston run is labelled** (the owner's decision, DECISIONS item 29; it replaces the earlier rule, which labelled a piston run only when `ramp_s` was exactly 0).
- *Why.* A ramp of 1e-9 s gives the sudden-start result to 3.6e-10 of each column's largest value (`verify-run2d/piston-tiny-ramp.log`) and was recorded as smoothly driven, without a label.
- *Now.* The sudden start reads `true` with the label of a jump. Every positive ramp reads `unclassified` with a second label, which says that no approved rule decides from the ramp time whether the shock is smoothly driven. No ramp reads `false`. The manifest schema is `amhd-run-manifest-3`.
- *What the second label does not say.* It does not put the run outside the qualified scope; the qualified smooth piston of v3 §9.3 carries it too.
- *Still the owner's:* how long a ramp must be. No threshold was invented.

**Limits.**

- No series archive is written from the solver (above). The per-cell data of a run are in its restart bundles.
- "Bit for bit" at a resume holds on one host: the run identity covers the executable file, not the shared mathematical library it loads.
- A resume is refused after any rebuild that changes the executable (choice f).

### Changes to part-1 files

- `apps/run.cpp` (the planar path of `amhd-run`), 20 December: the manifest schema is `amhd-run-manifest-2` with the entry for the class of the initial data; the output directory is created exclusively; memory that runs out is exit status 3; the pre-scan for the `problem` line follows the strict parser. The numerical output is unchanged: for the three example decks every file except the manifest is byte-identical to the output of the formal part-1 program (above). Since DECISIONS item 29 the schema is `amhd-run-manifest-3` and the class of the initial data has three values ([the run path](#two-dimensional-run-path-of-amhd-run-20-december-2026-development-results-outside-every-receipt-group)); the numerical output is again unchanged.

- `src/solvers/hlld.cpp`, `src/face_solver.cpp`, `src/riemann.cpp` and their headers now also return the constrained-transport coefficients. The fluxes are computed by the same statements as before.
- `include/amps_mhd/state.hpp`: `CompensatedSum` gains `Raw()` and `FromRaw()` (the three words of a compensated sum, for restart). No existing statement is changed.
- `CMakeLists.txt` and `cmake/AmhdTests.cmake`: new sources, the reference sub-packages, the archive, the group `meridian` and its tests. `reference/CMakeLists.txt` is untouched, so the digest of the part-1 reference sources is unchanged.
- `tests/run_review.sh` now prints each group's receipt verdict from the receipt file (former open item 6).
- `tests/expected/general.txt` and `tests/expected/bounded.txt` each gain the row `uct`.
- `MANUAL.md`, `README.md`, `DECISIONS.md` items 20, 21 and 22.
- After these changes the fourth formal part-1 job was run (`amhd-review.Q7wTbphR`, 20 December). All 37 earlier `general` rows, all 64 earlier `bounded` rows, all 48 `planar-release` rows and all 170 `qualification` rows have the same status, measured value (binary64), threshold and location as in `amhd-review.wem0CIe6`; the row `uct` is new in `general` and in `bounded` (`part2-stage-a/development-20261220/formal-checks/part1-rows-vs-wem0CIe6.txt`).
- After DECISIONS item 29 the fifth formal part-1 job was run (`amhd-review.kAueQdZq`, 20 December). All 321 rows of the fourth job have the same status, measured value (binary64), threshold and location, group by group (38, 65, 48 and 170), and there is no other row. The outputs of the four planar runs are byte-identical except the manifests, and the ten unit logs are byte-identical (`part2-stage-a/development-20261220/formal-checks/part1-rows-vs-Q7wTbphR.txt`).

## Part 2, stage B (in progress)

**Stage B is not qualified.** Its current formal run, on 22 to 23 December 2026 with the shock-front switch and the finer comparison of DECISIONS item 38, has 129 PASS and 5 FAIL of 134 rows and a receipt that reads FAIL; it is described first, and the implementation of the finer comparison after it. The second formal run, on 22 December 2026 with the switch (120 PASS and 3 FAIL of 123 rows; receipt FAIL), follows. The first formal run, on 21 December 2026 without the switch (103 PASS and 3 FAIL of 106 rows; receipt FAIL), follows it, and then the design and the development of the switch. Everything after those is the record of how stage B was built: unless marked as formal, its numbers are development output from the implementer's scratch build, and the formal runs supersede them.

### Third formal stage B run (22 to 23 December 2026, with the finer comparison)

**Result: 129 PASS and 5 FAIL of 134 rows, no ERROR and no SKIP; the receipt of `solar` reads FAIL. Stage B is not qualified.** The job is `test_output/axisymmetric_mhd/amhd-stage-b.kVHLOclh/`, from 22 December 2026, 21:26 CST, to 23 December 2026, 17:15 CST; the script ended with exit status 0. It repeats the second formal run on a source that adds the case `localized-finer` on 2,048×512 and the eleven rows `cap.finer.*` (DECISIONS item 38). The other groups: `general` 38 PASS of 38, receipt PASS; `meridian` 72 PASS and 6 FAIL of 78, receipt PASS WITH 6 ACCEPTED LIMITATIONS, as before.

**The five failing rows.**

| Row | Measured | Gate | Where | In the second formal run |
|---|---|---|---|---|
| `cap.u16.normal_speed` | 2.81% | 2% | 512×128 against 1,024×256, 45°, 5,160 s | FAIL, the same value |
| `cap.u16.compression` | 5.09% | 2% | 512×128 against 1,024×256, 45°, 10,020 s | FAIL, the same value |
| `cap.u16.face_phase` | 1.45 | 1 | 769×193 against 1,024×256 | FAIL, the same value |
| `cap.finer.normal_speed` | 5.58% | 2% | 1,024×256 against 2,048×512, 45°, 4,320 s | new row |
| `cap.finer.compression` | 3.03% | 2% | 1,024×256 against 2,048×512, 45°, 9,060 s | new row |

**The eleven rows of the finer comparison** (1,024×256 against 2,048×512).

| Row | Measured | Gate | Status | Where |
|---|---|---|---|---|
| `cap.finer.front_radius` | 0.455% | 1% | PASS | 45°, 4,320 s |
| `cap.finer.contact_radius` | 0.296% | 1% | PASS | 35°, 10,680 s |
| `cap.finer.normal_speed` | 5.58% | 2% | **FAIL** | 45°, 4,320 s |
| `cap.finer.compression` | 3.03% | 2% | **FAIL** | 45°, 9,060 s |
| `cap.finer.obliquity` | 1.76° | 2° | PASS | 45°, 4,320 s |
| `cap.finer.sheath_inventory` | 2.91% | 3% | PASS | 0°, 5,400 s |
| `cap.finer.thickness` | 4.29% | 5% | PASS | 45°, 4,320 s |
| `cap.finer.separation` | 1.0054 | above 1 | PASS | 25°, 7,800 s |
| `cap.finer.core_samples` | 77 | at least 60 | PASS | 15° (81 at 0°) |
| `cap.finer.core` | 0.970 | at most 1 | PASS | 0°, 5,400 s, sheath inventory |
| `cap.finer.odd_even` | 9.0e-6 | 1e-3 | PASS | output at 10,680 s |

**Angle by angle** (diagnostics `cap.angle.fine_finer.*`; no vote). "Largest over its gate" is the largest of the seven differences, each divided by its gate; a value above 1 is outside a gate.

| Angle | Scored outputs | First scored | Compression | Normal speed | Sheath inventory | Largest over its gate |
|---|---|---|---|---|---|---|
| 0° | 81 | 5,400 s | 1.16% | 0.58% | 2.91% | 0.970 |
| 15° | 77 | 5,580 s | 1.06% | 0.51% | 2.71% | 0.902 |
| 25° | 43 | 7,620 s | 1.82% | 0.45% | 0.83% | 0.910 |
| 30° | 0 | none | | | | |
| 35° | 109 | 3,720 s | 2.75% | 0.51% | 2.01% | 1.375 |
| 40° | 112 | 3,540 s | 2.27% | 1.59% | 1.49% | 1.134 |
| 45° | 99 | 4,320 s | 3.03% | 5.58% | 2.84% | 2.790 |
| 60° | 0 | none | | | | |

- **Inside the core of the drive the two finest meshes agree within every gate.** The second formal run had no scored sample at 0° to 35°; this one has 81, 77 and 43 at 0°, 15° and 25°. This is what DECISIONS item 37 asked for.
- At 0° and 15° the quantity nearest its gate is the sheath inventory, 2.91% and 2.71% against 3%. The row `cap.finer.core` passes by 3% of its gate.
- **The two failures lie on the flank,** at 35° to 45°. The drive is full to 25° and ends at 45°.
- At 30° no output is scored on both meshes.

**The two failures, output by output** (read-only analysis after the run, `test_output/axisymmetric_mhd/amhd-stage-b.kVHLOclh-analysis/`; not rows of record; it reproduces the sample counts and the two failing values from the saved surface tables).

- *Normal speed* is above 2% at six outputs, all at 45° and from 4,320 s to 4,620 s. These are the first six outputs scored at that angle. From 4,680 s on it is below 1.8%, and it falls to 0.2% to 0.4%. Its mean over the 99 outputs is 0.66%.
- *Compression* is above 2% at 2 outputs at 35° (among the first ten scored there), at 7 of 112 outputs at 40° and at 54 of 99 outputs at 45°. At 45° the 1,024×256 mesh reads 2.0% to 2.5% above the 2,048×512 mesh from 6,300 s on. This failure is sustained, not a start-up effect.

**Order of convergence on the flank** (diagnostics `cap.order.*`; no vote; mean signed differences over the outputs scored on all three meshes).

| Angle | Quantity | 512×128 to 1,024×256 | 1,024×256 to 2,048×512 | Observed order |
|---|---|---|---|---|
| 45° (85 outputs) | compression | +3.04% | +2.06% | 0.56 |
| 45° | normal speed | +1.24% | +0.38% | 1.69 |
| 45° | front radius | +0.50% | +0.21% | 1.25 |
| 40° (88 outputs) | compression | +1.05% | +1.01% | 0.05 |
| 40° | normal speed | +1.71% | +0.66% | 1.37 |
| 40° | front radius | +0.25% | +0.15% | 0.73 |

- **The compression on the flank converges more slowly than first order between these meshes.** At 40° the second difference is as large as the first.
- The normal speed converges at an order between 1 and 2.
- At 0° to 35° the 512×128 mesh has no scored sample, so no order is defined there.
- DECISIONS item 38 named this before the run as what it does not address: the convergence on the flank, and the way the tracker fits the state behind a front that is followed by a steep gradient.

**Against the forecast of item 38,** which was stated before any output.

| Forecast | Outcome |
|---|---|
| `cap.finer.compression` may fail, with about 2.5% | FAIL, 3.03% |
| `cap.finer.normal_speed` may fail on the first scored outputs of an angle; first order predicts 1.4% at most and 0.6% on average | FAIL on the first six outputs scored at 45°, with 5.58%, far above the prediction; the mean, 0.66%, is as predicted |
| `cap.finer.core` passes, perhaps close to its gate at 15°, in compression | PASS at 0.970, close to its gate, but at 0° and in the sheath inventory; the compression differs by 1.2% at most |
| `cap.finer.core_samples` and `cap.finer.odd_even` pass | PASS: 77 samples, and 9.0e-6 |

**The rows that existed before.**

- *Stage A:* 130 rows, all equal to those of the second formal job in every compared field.
- *Stage B:* 251 rows are in both jobs. 238 are equal in every compared field, and no status differs. All 123 earlier voting rows keep their status, 120 PASS and 3 FAIL.
- The 13 rows that differ: 4 differ only in a directory name; 5 are rows over every arm, which now include the new arm (`cap.ct_drift`, `cap.heating.integral`, `cap.ledger`, `cap.sector35.ledger`, `cap.tag.bounds`); 4 are rows of the timing pilot.
- 70 rows are new: the eleven above and 59 diagnostics.

**Cost.**

- *Timing pilot:* 73.0 core-hours against 100 and 142.6 GiB against 200, so the campaign started without a question, at 02:44 CST. The pilot measures wall time, and the owner's nightly AMPS test shared the processors of the job at that time. With the pilot numbers of 22 December 2026 the projection is 52 core-hours.
- *Campaign:* eighteen cases, each with exit status 0; 36.5 core-hours and 139.8 GiB.
- *`localized-finer`:* 13.2 hours on one processor, 14,302 accepted steps, no rejected attempt and no fallback of the face solver; 30 GB.
- *Scorer:* 2,479 s against its limit of 14,400 s.

**What is not changed.** No gate, definition, stencil or sensor parameter. The five failing rows are FAIL on record.

**For the owner** (DECISIONS item 37 and step 6 of item 38).

- How the three failing rows of §16 (`cap.u16.*`) are recorded, now that the comparison of 1,024×256 with 2,048×512 is in.
- How the two failing rows of the finer comparison are recorded. They are rows that the owner approved with gates, and they fail.
- Whether a design for the flank is wanted. Item 38 names two subjects that it does not address: the convergence on the flank itself, and the tracker's fit of the state behind the front. A change of either is a new design and needs the owner's approval before any code.
- The owner decided on 23 December 2026 to leave the five rows FAIL for now and to have the flank studied first (DECISIONS item 39). The study is under [Flank study](#flank-study-decisions-item-39-23-december-2026).

### Second reading of the front (DECISIONS item 40; 24 December 2026)

**State: the known-answer rows on the manufactured field pass, 8 of 8, after the owner's decision of item 41. Part D, the plane shock run by the solver, was run on 25 December 2026 by the owner's decision of item 42 and gave 6 FAIL of its 6 rows. The work stopped there. The owner then decided that the test of part D is replaced (item 43). The owner approved the replacement on 25 December 2026 (item 44). Its test is written. Its development runs on 512×128 and 1,024×256 gave 6 FAIL of its 6 rows on 25 and 26 December 2026, and the work stopped there. The eleven campaign rows are written and have not been run on the run matrix. No formal run has been made.** The five failing rows of the run of record stay FAIL. The full text, with every rule, gate and departure, and the record of the work, is DECISIONS items 40 to 44 and readings ae, af and ag of item 31.

**No formal run was made from the source tree as it stands.** Since 25 December 2026 the inventory lists the six rows `wall.*` in place of the rows `incline.*` (item 44), and the tests `solar.wall-512x128`, `solar.wall-1024x256` and `solar.wall-order` are registered in place of `solar.incline`. The eleven rows that end in `.r2` wait for the rows `wall.*`: they are SKIP unless those pass.

**What the owner approved** on 24 December 2026 (item 40; recorded at 14:37 CST, before any code).

- **A second normal of the front, fitted over a fixed angle** (±2.109375°, the six columns of 1,024×256), beside the present one over six columns. The two meshes of a pair then fit the shape of the front over the same angle.
- **A second compression, from the jump conditions:** the compression of the ideal fast shock that moves at the tracked speed into the tracked upstream state. It is not a measurement of the plasma behind the front, and the fitted downstream state is replaced nowhere.
- **Eleven new rows of the campaign** (`cap.u16.*.r2`, `cap.finer.*.r2`), one for every row that uses the normal speed, the compression or the obliquity, with the gates of §16 unchanged and the same scored outputs.
- **Known answers first:** eight rows on the manufactured field (part C), then six rows on a plane shock computed by the solver (part D).
- **The order of work:** if a known-answer row is not PASS, stop and report; the campaign rows are then SKIP.
- **What stays as it is:** the 134 rows with their gates and definitions, the tracker's stencils, which outputs are scored, the solver and the decks.

**What the owner decided after the first known-answer run** (item 41; recorded at 22:16 CST, before the code was changed). That run gave 6 PASS and 2 FAIL. The owner chose the second of three options: the obliquity and the ideal jump of the second reading take the tracker's far upstream fit, the six cells beyond the quiet cells, in place of the quiet-cell fit. Fixtures, gates, rows and judged points stay. The first reading is untouched.

**The known-answer result** (development build `test_output/axisymmetric_mhd/amhd-dev-r2.yJGHcozt/`, 24 December 2026; not a formal job).

| Row | Gate | With the far fit, 22:17 to 22:44 CST | With the quiet-cell fit, 14:49 to 15:10 CST |
|---|---|---|---|
| `track.r2.normal` | 1° | 0.0851°, PASS | 0.0851°, PASS |
| `track.r2.speed` | 0.01 | 0.00535, PASS | 0.00535, PASS |
| `track.r2.compression` | 0.01 | 0.000329, PASS | 0.00261, PASS |
| `track.r2.obliquity` | 1° | 0.0851°, PASS | 0.0847°, PASS |
| `track.r2.inclined.normal` | 1° | 0.503°, PASS | 0.503°, PASS |
| `track.r2.inclined.speed` | 0.01 | 0.00697, PASS | 0.00697, PASS |
| `track.r2.inclined.compression` | 0.01 | 0.00864, PASS | 0.193, **FAIL** |
| `track.r2.inclined.obliquity` | 1° | 0.502°, PASS | 1.589°, **FAIL** |

Now 8 PASS, no FAIL, no ERROR, no SKIP. No judged point was unresolved or lacked the second reading (23,424 points on the first fixture, 11,158 on the inclined one).

The inclined fixture by mesh and by the half-width of its smeared layer, with the far fit (`compression_jump`; obliquity):

| Mesh | 1.5-cell layer | 3-cell layer |
|---|---|---|
| 512×128 | 0.00515; 0.302° | 0.00864; 0.502° |
| 1,024×256 | 0.00247; 0.097° | 0.00569; 0.117° |
| 2,048×512 | 0.00158; 0.076° | 0.00368; 0.062° |

- **The margin is thin in one case:** 0.00864 against the gate of 0.01, on 512×128 with the 3-cell layer.
- **The rerun was not blind for four of the six cases.** The numbers on 512×128 and 1,024×256 had been seen before the decision. The two cases on 2,048×512 and the first fixture had not.

**Why the first run failed** (a read-only diagnosis after its output; DECISIONS item 40, "Diagnosis").

- **The second normal and the second speed were right.** With R3's exact upstream state and the tracked second normal and speed, the ideal jump at the worst point is 3.991112 against the exact 3.991087.
- **The upstream pressure of the quiet-cell fit was wrong on the 3-cell layer:** 113 times too high at the worst point. The manufactured layer has an exponential tail, the pressure rises 1,730-fold across this front, and the quiet cells start two cells beyond the layer. The ideal jump needs the upstream pressure itself.
- **The first reading has the same weakness on that layer** (fitted density ratio off by up to 9.5%, obliquity by up to 1.43°) and keeps it: its upstream state stays the quiet-cell fit. The accuracy rows of item 30 use the 1.5-cell layer alone.
- **The campaign's fronts do not show it.** In the archives of the run of record the tracker's two upstream pressure fits agree to 2e-4, except at the first outputs after the front forms on the flank of 2,048×512 (up to 4.6% at 45°).
- **What the far fit gives up:** its cells reach 13 cells beyond the layer instead of 6, and the reading assumes a smooth upstream that far.

**What is done.**

- The inventory `tests/expected/solar.txt` was extended before any code: 159 named rows and 13 prefixes, SHA-256 `1cd5acc260b9a96b0cd98a4b4ea763c471543a04a46264d017fa89359ac61281`. No earlier line changed.
  - *Changed on 25 December 2026 at 22:36 CST by item 44, again before any code of the test concerned.* The six rows `incline.*` and the prefixes `incline.first.` and `incline.order.` left it; the six rows `wall.*` and the prefixes `wall.first.`, `wall.order.`, `wall.missing.`, `wall.upstream.` and `wall.start.` entered. 159 named rows and 16 prefixes, SHA-256 `d3ba6fce9a6a6c42d7d4957ecb40902ad852fb115e215f2454a0f20e2128d319`. The other 153 rows and 11 prefixes are unchanged.
- The second reading is in the tracker (option `surface_fit_half_angle_rad`; off by default). The series recorder writes it as seven more columns of `tracks/surfaces.tsv`, and `amhd-run` turns it on for `solar-cap-1`. MANUAL Sections 12.8.2 and 12.10 describe both.
- The eight known-answer rows of part C are in `tests/test_solar_tracker.cpp`.
- The eleven campaign rows of part B are in the scorer, `tests/test_solar_campaign.cpp`, with the rule for a missing second reading, the check that an archive was written with the half-angle, their own predecessors and the diagnostics `cap.r2.*` (reading ae). The scorer compiles without a warning. It has not scored the run matrix.
  - *Development rehearsal, 24 December 2026, 22:44 to 23:56 CST; development matrix, no row of record.* The development campaign made and scored with this source gives all 210 rows and diagnostics of the development campaign of 22 December, made before item 40, equal in every compared field. The eleven new rows were written without an ERROR and without a missing second reading. The meshes of that matrix are too coarse to say anything about the campaign.
  - *Rehearsal on the archives of the run of record, 24 December 22:44 to 25 December 2026 00:12 CST; read-only, no solver, no row of record.* The changed scorer gives all 211 rows and diagnostics that the run of record has from the scorer, equal in every compared field, the 36 voting rows with their five FAIL among them. The eleven new rows are ERROR there, as they must be: those archives were written before the second reading existed. No file of the formal campaign changed.
- Part D: the program `tests/test_solar_incline.cpp` was registered as the test `solar.incline` from the owner's decision of item 42 until item 44. It is still built and no longer registered. Its numbers are reading af. Its result is under "Part D" below.
- A development check of the changed code before item 41 (15:12 to 15:25 CST): every target builds without a warning; the group `general` and eleven quick `solar` tests around the tracker and the archive pass; their 24 `solar` rows, the 14 tracker rows of item 30 among them, and the 38 `general` rows equal those of the run of record value for value. After item 41 the first reading gives the same numbers on the first fixture as the rows `track.shock.*` of record.

**What is not done.**

- The eleven campaign rows have no result. No archive of the run matrix carries the new columns; that needs the formal stage B rerun, which the approved order places after a part D that has passed.
- The formal stage B rerun (about 20 hours) and the formal part-1 rerun were not made. That the 134 rows, the 130 of stage A and the 510 of part 1 come out value for value on this source is therefore not shown by a formal run.

**Part D: run on 25 December 2026; 6 FAIL of 6 rows** (DECISIONS item 42; development build, 13:27 to 14:31 CST; no row of record).

The owner approved reading af as recorded, with its start from a jump as a departure from item 19 for this test alone ("i approve; continue"; recorded at 13:26 CST, before any run of part D). The problem: a slab with 2,673 times the density and pressure of the gas at rest drives a plane Mach 3 shock along the axis; the exact solution is that of the plane Riemann problem; mesh and method are those of the campaign.

| Row | Value | Gate | Status | Largest at |
|---|---|---|---|---|
| `incline.512x128.front_radius` | 0.0553 | 0.01 | FAIL | 35°, 6,600 s |
| `incline.512x128.normal_speed` | 0.1476 | 0.02 | FAIL | 55°, 4,440 s |
| `incline.512x128.compression` | 0.0640 | 0.02 | FAIL | 55°, 4,440 s |
| `incline.1024x256.front_radius` | 0.0481 | 0.01 | FAIL | 45°, 4,080 s |
| `incline.1024x256.normal_speed` | 0.0954 | 0.02 | FAIL | 55°, 3,900 s |
| `incline.1024x256.compression` | 0.0435 | 0.02 | FAIL | 55°, 3,900 s |

- **Each row fails on two counts.** Its value is above the gate, and scored outputs are missing, which by reading af fails the three rows of the mesh: 153 of 366 on 512×128 and 486 of 506 on 1,024×256. In nearly all of them the tracker's status is `folded` (135 and 443); in the rest it is `speed_unresolved`.
- **Status FAIL, not ERROR.** The programs ran to the end, both archives are sealed and the criterion was evaluated. The runs took 555 s and 3,319 s of one core, with no rejected step and no substitute of the face solver.
- **The cause is in the computed flow, not in the reading of it** (read from the stored outputs; no solver was run again).
  - The shock that forms from the jump is stronger than the exact one and stays so to the end. Next to the axis, where the front lies along the mesh, the pressure behind the front is 13.4 to 14.1 p₀ at 600 s and 11.5 to 11.6 p₀ at 6,600 s on 512×128; the exact value is 11 p₀. The front is then ahead of the exact one by 3.7% on 512×128 and by 2.6% on 1,024×256.
  - Away from the axis the excess is larger: at 6,600 s the largest pressure of the shocked layer is 12.3, 13.3 and 14.0 p₀ at 35°, 45° and 55° on 512×128, and 11.7, 12.1 and 12.7 p₀ on 1,024×256. At 45° and 55° the front of the finer mesh is not nearer to the exact one.
  - The run conserved mass, momentum and energy: the ledger of each archive closes to 2 × 10⁻¹⁶.
- **The tracker reads the computed front where it is.** The tracked radius lies within 0.52 radial cells of the radius at which the stored density falls through twice the density at rest. The second normal speed lies within 2.1% (512×128) and 0.8% (1,024×256) of the speed that the jump conditions give for the stored pressure behind the front.
- **The missing outputs.** `folded` means two layers of one ridge in one column; the tracker then gives no radius in any column of that ridge. A plain look at the stored velocity at 4,200 s finds several compression layers in one column only between 74° and 78°, next to the outer boundary, where the computed front, being ahead, meets the exact state imposed beyond the boundary. Where the fold lies in each output was not established.
- **What the rows say.** They are FAIL and stay FAIL. They say nothing about the second reading on an inclined front, for or against: they compare with the exact solution, and the computed flow is not that solution within the gates. The eight PASS of part C stand as they were.
- **The estimate of reading af was wrong.** It took 13 cells between slab gas and front as enough for the start to be left behind. On the axis of 512×128 the pressure behind the front is still 5% high with 44 to 52 cells.
- **Not shown:** at which step of the method the excess pressure arises, and whether it vanishes on finer meshes. No run was made to find out. It is a start-up error of the kind that item 19 keeps out of the qualified scope.
- **Not changed after the output:** no gate, angle, interval, fixture or line of code.
- **Stopped, as item 42 provides.** The formal stage B rerun and the formal part-1 rerun were not started.
- Rows, archives, scripts and outputs: `test_output/axisymmetric_mhd/amhd-dev-r2.yJGHcozt/partd/` (`incline.run2.out`, `run2/`, `diag/`).

**The owner's decision on part D (DECISIONS item 43; 25 December 2026, recorded 15:04 CST).** The owner's message reads "Replace the test". A known-answer test whose shock is not launched by a large jump takes the place of the test of part D, and it is designed on paper first: no code of it is written and nothing of it is run before the owner has approved the design. The record of the six FAIL stays. The gates of part D and its angles are not changed because of that result.

**The replacement (DECISIONS item 44; proposed at 15:31 CST and approved by the owner on 25 December 2026, recorded 22:36 CST).** The owner's message reads "i approve the design; continue".

- *Problem.* One uniform gas fills the mesh of the campaign and moves toward the equatorial plane at twice its sound speed. The plane is the campaign's reflecting boundary. A plane shock leaves it: Mach 3, compression 3, front speed 1.5e6 m/s, the gas behind at rest. The front, the angles and the gates are those of part D; the exact answer comes from the Riemann solver of the reference package.
- *What it removes.* The step of 2,673 inside the mesh, the slab edge that cut obliquely through the cells, the contact and the rarefaction. The plane where the shock starts is a mesh line.
- *What it keeps: a sudden start.* At the plane the gas meets its mirror image. This is the sudden piston of part 1 seen from the piston, and item 19 counts that as a start from a jump. The owner set item 19's condition aside for this test and for nothing else, as item 42 did for part D. The formal part-1 rows of the sudden piston put the front 0.07 to 0.11 cells from its place; that evidence is for a planar mesh, Mach 1.87 and no shock-front switch.
- *Scored.* The 24 outputs from 9,600 s to 10,980 s, the same on both meshes and at all five angles, fixed from the exact solution. They are the last outputs at which the front at 55° still has its cells inside the outer boundary; the front then leaves the mesh at 65.5° to 61.7°.
- *Rows.* Six: `wall.512x128.front_radius`, `.normal_speed`, `.compression` and the same on 1,024×256, with the gates 1%, 2%, 2%. They are the predecessors of the eleven rows of part B in place of the rows `incline.*`.
- *Read from the stored outputs of part D for this design, read-only.* The tracker gave no radius at 53 of 115 outputs on 512×128 and at 101 of 115 on 1,024×256, because the front's ridge had two layers in some column. At 47 and 67 of those outputs every such column was steeper than 60° (the least steep at 67.9° and 67.3°). At the others a second layer lay toward the material boundary or, weak, below 30° near the front. The proposed problem has no material boundary and scores when the steepest column of the front is at 65.5° or less. This is evidence, not a proof.
- *Known thin margin.* The start shifts the front by a fraction κ of the cell at the plane; at a fixed angle the relative error of the radius, κ Δθ tan θ, does not shrink with time. At 55° on 512×128 it is 0.18% for κ = 0.1 and 0.88% for κ = 0.5, beside a reading error of up to 0.30%, against the gate of 1%. The radius row of 512×128 can fail on the start alone. Speed and compression change only by the square of the tilt.
- *Not known before the run:* κ; whether the tracker refuses at scored outputs; how well the uniform flow ahead of the front is held on the polar mesh; what the inner sphere does to the front near the axis (the row at 0° is on the part of the front that passed over it); the cost (about 75 minutes and about 7.5 hours of one core each).
- *The two choices: the owner took the first of each.* The three rows of a mesh are FAIL when fewer than 18 of the 24 scored outputs at an angle have all three numbers; otherwise they are judged on the samples that have them. The six rows `incline.*` left the inventory, and their record stays.
- Arithmetic and read-only programs: `test_output/axisymmetric_mhd/amhd-dev-r2.yJGHcozt/wall-design/` and `partd/diag/` (`layers`, `front_folds`, `front_folds_all`, `fold_causes.py`).

**Work on the replacement (DECISIONS item 44, "Record of the work"; item 31, reading ag). Development build; no row of record.**

- *Before any code:* the approval recorded at 22:36 CST, the inventory changed at 22:36 CST, and what item 44 left open recorded as reading ag at 22:40 CST.
- *Reading ag in short.* One program, `tests/test_solar_wall.cpp`, and three tests: `solar.wall-512x128` and `solar.wall-1024x256`, one run each, and `solar.wall-order`, which runs no solver. The solver has no passive tag. It is stopped every 600 s to 9,000 s, at 9,420 s and then every 60 s to 11,160 s; the archive begins at 9,420 s. The scored outputs are constants of the program, and it stops with ERROR if the rule of item 44 does not give them.
- *The program* builds without a warning. The scorer of the campaign names `wall.` in place of `incline.` among the predecessors of the rows that end in `.r2`; nothing else in it changed.
- *Construction mode, 22:49 CST, no solver.* The oracle gives a pressure ratio of 11, gas at rest behind the front, a front speed of a₀ and a compression of 3, each to rounding. The rule gives output 183 as the last scored one. The table of item 44 is reproduced.
- *Wiring run on 128×32, 22:49 to 22:56 CST; not rows.* The program ran to the end: 3,545 steps, the archive sealed and read back, 34 diagnostics written. The gas ahead of the front stays uniform to 1.4e-3 and the tracker finds no candidate there. All 120 samples are missing with the tracker's status `folded`; on that mesh this says nothing about the rows.
- *Two points that the paper design did not weigh, noted before the two runs.*
  1. The shock crosses the mesh slowly: about 67 steps for one cell at 20 R☉, against 13 in part D. Such a shock leaves more ripple behind it. On 128×32 the pressure behind the front swings by ±7% next to the axis and by ±1% to ±2% from 25° to 55°, and the ripple gives the tracker second layers. If it is as strong on the two meshes of the rows, samples will be missing there.
  2. The speed of the front is the difference of the shock's speed in the gas (3 a₀) and the speed of the gas (2 a₀). An error of the Mach number enters it three times as large: 1% in the pressure behind the front is 1.5% in the speed of the front, against the gate of 2%.
- *The two runs* were started at 23:01 CST, side by side on two cores (`wall/run1/` in the development directory).

**Result on 512×128 (25 December 2026, 23:01 to 23:52 CST): 3 FAIL of 3 rows. Development build; not rows of record.**

| Row | Value | Gate | Status |
|---|---|---|---|
| `wall.512x128.front_radius` | none: no scored sample has a value | 0.01 | FAIL |
| `wall.512x128.normal_speed` | none | 0.02 | FAIL |
| `wall.512x128.compression` | none | 0.02 | FAIL |

- **Why they fail.** All 120 scored samples are missing: at every scored output and angle the tracker gives the front point the status `folded`. The approved rule needs 18 of 24 outputs with all three numbers at each angle; each angle has none. The run itself ended normally (14,249 steps, no rejected attempt), so the rows are FAIL and not ERROR.
- **The computed flow is close to the exact one.** The gas ahead of the front stays uniform to 1e-4. The density step lies 0.6 to 1.1 radial cells ahead of the exact front, 0.3% to 0.6% of the radius, at every time from 1,200 s on. Behind the front the density is within 1% to 3% of the exact value in the first eight cells.
- **What the tracker sees** (read from the stored output with the library's tracker; no solver). It finds the front in every column below 58°, within 1.4 cells of the exact front. Behind it, from 4 cells on, it finds a train of weak compressions that fades away from the front: about eleven candidates in a column, with velocity drops of 0.002 to 0.11 a₀ against the front's 2 a₀. The largest are next to the axis. The tracker takes a drop above about 0.002 a₀ as a candidate. These layers join the ridge of the front, and a ridge with two layers in any column is refused as a whole.
- **Cause, as far as it is established.** A ripple of the solver behind the captured front, of 0.1% to 5% of the velocity jump, together with the tracker's threshold and its rule for a ridge. It is point 1 of the note made before the runs. That the ripple comes from the slow passage of the shock through the mesh agrees with what is seen and is not proven.
- **What the rows say.** They are FAIL and stay FAIL. They say nothing about the second reading, for or against: the tracker gave no reading at any scored sample.
- **Not changed after the output:** no gate, angle, scored output, rule or line of code.
- **Stopped, as item 44 provides.** The eleven rows of part B are SKIP and no formal run is made. The run on 1,024×256 was started together with this one and was left to end, so that its three rows have a result; it is below.
- Rows, archive, programs and outputs: `test_output/axisymmetric_mhd/amhd-dev-r2.yJGHcozt/wall/` (`run1/`, `wall-512x128.run1.out`, `diag/`).

**Result on 1,024×256 (25 December 2026, 23:01 CST, to 26 December 2026, 04:18 CST): 3 FAIL of 3 rows. Development build; not rows of record.**

| Row | Value | Gate | Status |
|---|---|---|---|
| `wall.1024x256.front_radius` | none: no scored sample has a value | 0.01 | FAIL |
| `wall.1024x256.normal_speed` | none | 0.02 | FAIL |
| `wall.1024x256.compression` | none | 0.02 | FAIL |

- **Why they fail.** The same as on 512×128: all 120 scored samples are missing with the tracker's status `folded`. The run ended normally (28,532 steps, 19,022 s of wall time, no rejected attempt), so the rows are FAIL and not ERROR.
- **The computed flow is close to the exact one.** The gas ahead of the front stays uniform to 3e-5. The density step lies 0.6 to 1.1 radial cells ahead of the exact front, as on 512×128, which is now 0.2% to 0.3% of the radius.
- **The ripple does not weaken on the finer mesh.** The train of weak layers behind the front has the same spacing, about six cells, and the same strength on both meshes: next to the axis the velocity drops are 0.07 to 0.10 a₀ on 1,024×256 and 0.03 to 0.11 a₀ on 512×128. The pressure behind the front swings by 5.5% (5.8% on 512×128), and the gas there, at rest in the exact solution, moves at up to 0.17 a₀ (0.16 a₀).
- **What follows from the two meshes.** A finer mesh would not give these rows a value. With the tracker as it is, this test is not passed on any mesh. The ripple follows the cell, which agrees with a ripple made by the capturing of the shock; its link to the slow passage of the shock through the mesh stays unproven.
- **`solar.wall-order`** (26 December 2026, 04:19 CST; no solver): the three diagnostics `wall.order.*` have no value, because no row has one.
- **What the six rows say.** 6 FAIL of 6, and they stay FAIL. They say nothing about the second reading, for or against. The two runs show that the solver leaves a ripple behind this front, and that the tracker takes the ripple for further layers of the same front and refuses the front.
- **Not changed after the output:** no gate, angle, scored output, rule or line of code.
- **Stopped.** The eleven rows of part B are SKIP and no formal run is made. What is done with this test is open for the owner.
- Rows, archive and outputs: the same directory (`run1/rows/wall-1024x256.jsonl`, `run1/rows/wall-order.jsonl`, `wall-1024x256.run1.out`, `wall-order.run1.out`, `diag/*.1024x256.run1.*`).

### Flank study (DECISIONS item 39; 23 December 2026)

**State: made; nothing of it is a row, and nothing was changed.** The owner decided on 23 December 2026 that the five failing rows stay FAIL for now and that a read-only study comes first: is the difference of 2% to 3% in compression on the flank in the solution, or in how the tracker reads the state behind the front? The study read the saved archives of job `amhd-stage-b.kVHLOclh`. Its plan and the wording of its finding were recorded in DECISIONS item 39 before any of it was computed. Scripts, outputs and every number: `test_output/axisymmetric_mhd/amhd-stage-b.kVHLOclh-analysis/` (`README.txt`, files `e0` to `e6`).

**The finding.** In the wording fixed in advance it reads "in the solution". What that means here:

- **The shock's own jump is converged.** The compression that the front's motion implies (the jump of an ideal fast shock for the upstream state and the normal speed of the front) agrees between 1,024×256 and 2,048×512 to 0.4% in the mean at 45°, 0.2% at 40°, 0.03% at 35° and 0.01% at 0° and 15°.
- **The flow farther behind the front agrees.** Between 0.2 and 0.5 of the sheath thickness behind the front the density agrees in the mean to 0.7% or better at every angle. The pressure behind the flank agrees less well, 1.0% to 1.9%.
- **What differs is the solution within about 15 cells behind the captured front.** This layer is tied to the mesh. The tracker's stencil lies inside it on every mesh, 7 to 13 cells behind the front, and its straight line is extended from there to the front.
- **Why the flank and not the nose.** On the flank the state behind the shock falls steeply, about 20% per solar radius in density, and the front crosses the radial columns at 51° to 57°, so the layer is 8 to 10 radial cells wide. At the nose the state behind the shock is nearly flat.

**The tracker's compression over the motion-implied one, on each mesh** (means over the scored outputs).

| Angle | 512×128 | 1,024×256 | 2,048×512 |
|---|---|---|---|
| 0° and 15° | not scored | −1.0% to −1.2% | −0.4% |
| 35° | not scored | +0.9% | +0.2% |
| 40° | +3.0% | +2.2% | +1.3% |
| 45° | +7.0% | +4.4% | +2.2% |

The reading comes nearer to the motion-implied value with each refinement, by a factor of 1.6 to 2.

**The three measures between the two finest meshes** (mean difference; largest in brackets).

| Angle | Tracker's compression | Read over the same window in metres | Implied by the front's motion |
|---|---|---|---|
| 0° | 0.7% (1.2%) | 0.02% (0.5%) | 0.01% (0.03%) |
| 15° | 0.8% (1.1%) | 0.2% (0.5%) | 0.01% (0.03%) |
| 35° | 0.7% (2.8%) | 0.6% (2.1%) | 0.03% (0.14%) |
| 40° | 0.9% (2.3%) | 4.2% (7.2%) | 0.20% (0.9%) |
| 45° | 1.7% (3.0%) | 5.3% (6.3%) | 0.40% (4.0%) |

- The same window in metres is the stencil of the coarser mesh. On the flank it lies inside the layer of the coarser mesh, and the two meshes then differ more than by the tracker's own reading. This is what makes the finding read "in the solution".
- The 4.0% at 45° occurs on the first outputs scored there; with a normal taken over the same angle on both meshes the largest value is 1.5%.

**The normal speed on the first outputs at 45°.** Both meshes use the same fit in time, and the radial speed of the front agrees to 0.4%. The direction of the normal differs by 1.8°, which is the 5.6%. The tracker fits the shape of the front over ±6 columns on every mesh, which is twice the angle on the coarser mesh. With a normal over the same angle on both meshes the normal speed differs by 1.3% to 2.1% on those outputs. About one third of the 5.6% is thus a difference of the front's shape, and the rest is the fit.

**Limits of the study.**

- It does not show the solution within 15 cells of the front on a mesh finer than 2,048×512.
- The numbers were computed after the formal result was known. They explain it; they are not a test of a new reading.
- The first versions of two of its scripts interpolated between columns at equal radius, which blends two shifted profiles on the flank. They were replaced, and both versions are kept.

**Open for the owner.** Nothing is recommended as decided.

- How the five failing rows are recorded.
- Whether the flank is declared an unsupported interval, with the core of the drive as the qualified one.
- Whether a design is wanted that changes how the state behind a front is read, or how the shape of the front is fitted. Either is a change of an approved definition or stencil and needs the owner's approval before any code (DECISIONS item 38, "What this item does not address"). **The owner asked for such a design on 24 December 2026 and approved it the same day; its state is under [Second reading of the front](#second-reading-of-the-front-decisions-item-40-24-december-2026).**

### Finer comparison of the cap (DECISIONS item 38): implementation and development results (22 December 2026)

**State: implemented; the formal run is made, and its result is under [Third formal stage B run](#third-formal-stage-b-run-22-to-23-december-2026-with-the-finer-comparison). Nothing below is a row of record.** The owner approved the design on 22 December 2026 (DECISIONS item 38) in answer to item 37. Item 31, reading ad, records what the code needs beyond item 38; it was written before any of the code was compiled or run and is open to the owner.

**What was added.**

- *One case of the campaign,* `localized-finer`: the deck of `localized-fine` with `nr=2048` and `ntheta=512`, one arm. The run matrix has eighteen cases. The list of cases starts with it, because it is the longest.
- *Eleven rows,* `cap.finer.*`: the eight rows of the base comparison for 1,024×256 against 2,048×512, with the gates of §16; `cap.finer.core_samples` (at least 60 scored samples at each of 0° and 15°); `cap.finer.core` (the comparison at 0° and 15° alone); and `cap.finer.odd_even` (the odd–even measure on the new arm). The inventory `tests/expected/solar.txt` lists 134 rows and 9 diagnostic prefixes (SHA-256 `ec0a6d3c…c1af`); the 123 rows and 7 prefixes of before are unchanged in it.
- *Diagnostics without a vote:* `cap.angle.` (512×128 against 1,024×256, and 1,024×256 against 2,048×512, angle by angle) and `cap.order.` (the observed order of convergence over the three meshes), and under existing prefixes the unscored outputs of the new comparison and the diagnostics of the switch for the new arm.
- *Unchanged:* the 123 rows, their gates and their definitions; the tracker and the sensor; the library. `cap.u16.*` keeps 512×128 against 1,024×256, and its three failing rows stay FAIL (item 37).

**Files changed.** `tests/expected/solar.txt`, `tests/support/cap_campaign_matrix.hpp` and `tests/test_solar_campaign.cpp`; texts and comments only in `tests/test_solar_pilot.cpp`, `cmake/AmhdTests.cmake` and `tests/run_stage_b.sh`. These six files are the whole difference between the source lists of the formal jobs `amhd-stage-b.usqtPnL3` and `amhd-stage-b.kVHLOclh`. The scratch build has exit status 0 and no compiler warning.

**The order of the work, as it went** (DECISIONS item 38, "Record of the work").

| Time (CST) | Step |
|---|---|
| 20:15 | The owner's approval is recorded, before any code |
| 20:18 to 20:19 | Drafts of the run matrix and of part of the scorer are begun outside the source tree. *This is a departure from step 2 of item 38, which puts the inventory first;* nothing was compiled or run, and it is recorded in item 38 |
| 20:21 | The text of the extended inventory is fixed; its hash is recorded at 20:25 |
| 20:25 | Reading ad is recorded |
| 20:28 | First compilation of the scorer, outside the source tree |
| 20:37 | The formal part-1 run on the earlier source ends; until then no non-Markdown file of the source tree was changed |
| 20:38 | The inventory is put in place; its hash is the recorded one |
| 20:39 | The code is put in place; it is byte-identical to the drafts |
| 20:29 to 21:24 | Development: the rehearsal, the development matrix and the smoke run (below) |
| 21:26 | The formal stage B run is started |

**Development results (none is a row of record).**

- *Rehearsal of the changed scorer on the archives of the formal run of 22 December 2026* (`test_output/axisymmetric_mhd/amhd-dev-finer-rehearsal.BbGyNisN/`). The archives are read through links and are not changed; no solver runs. The name `localized-finer` is linked to an existing one-arm run, once to `localized-phase` (769×193) and once to `localized-fine-halfcfl`.
  - Each rehearsal wrote 211 rows. 141 of them are rows that the formal run has as well: 137 are equal in every compared field, the three FAIL rows of record among them, and 4 differ only in a count of arms or of tag values, because the linked run is counted twice. So the changed scorer reproduces the campaign rows of record from the same archives.
  - The new rows were exercised in both states. Linked to `localized-phase`: `cap.finer.core_samples` FAIL (20 samples at 15° and 43 at 0°, against 60), `cap.finer.compression` FAIL (2.8%) and `cap.finer.normal_speed` FAIL (2.7%), the other eight PASS. Linked to `localized-fine-halfcfl`: all eleven PASS. **These numbers compare 1,024×256 with a run that is not the finer mesh. They are not results of item 38.**
  - The diagnostics agree with the read-only analysis of the formal run: `cap.angle.mid_fine.angle45` has 95 scored samples with compression 5.09% and normal speed 2.81%, the two failing values of record, and `cap.order.angle45.compression` has a mean difference of +3.19% between 512×128 and 1,024×256, where the analysis gave +3.2%.
- *Development matrix* (`test_output/axisymmetric_mhd/amhd-dev-finer.vTyQE2Ly/`): the eighteen cases on 64×16, 128×32, 256×64, 193×49 and 512×128 to 10,800 s, started by the run script. Every case ended with exit status 0, and `localized-finer` was started first. The scorer wrote 210 rows, 18 PASS, 18 FAIL and 174 diagnostics, with no ERROR and no SKIP. On these meshes most comparisons have no scored sample and are FAIL by definition 7. Against the development matrix made before the change (`amhd-dev-switch.OQPdjNgT`), 135 of the 140 common rows are equal in every compared field; the other 5 are rows over every arm, which now include the new arm.
- *Smoke run of departure 5* (`test_output/axisymmetric_mhd/amhd-dev-finer-smoke.VBkhAurD/`): `localized-finer` on 2,048×512 from the deck of the campaign, with the stop time 180 s. Nothing of it was scored.

  | Read | Value |
  |---|---|
  | Exit state | `exit_status=0`, `run_complete=true` |
  | Accepted steps to 180 s | 194; no rejected attempt, no fallback of the face solver |
  | Wall time | 525 s, with four outputs, beside other development runs |
  | Peak resident memory | 2.1 GiB |
  | One output | 174 MB, four times an output on 1,024×256 |
  | Checkpoint | 168 MB |

  *Projection for the formal case, not a measurement:* about 14,300 steps, about 11 hours on one processor and about 32 GB. Item 38 estimated 12 core-hours and 30 GB.

**The formal runs** (DECISIONS item 38, step 5).

- *Stage B:* job `test_output/axisymmetric_mhd/amhd-stage-b.kVHLOclh/`, from 22 December 2026, 21:26 CST, to 23 December 2026, 17:15 CST, with `AMHD_JOBS=4` and the campaign on processors 18, 25, 26, 27, 28, 29 and 34; code digest `9bac9141…ea6f`; inventory of 134 rows (`ec0a6d3c…c1af`). **Made: 129 PASS and 5 FAIL of 134 rows; receipt FAIL.** See [Third formal stage B run](#third-formal-stage-b-run-22-to-23-december-2026-with-the-finer-comparison).
- *Part 1:* job `test_output/axisymmetric_mhd/amhd-review.UyV8T8Ux/`, 23 December 2026, 17:15 to 18:06 CST, on the same code digest; script exit status 0. General PASS, bounded PASS, planar-release PASS WITH 2 ACCEPTED LIMITATIONS and qualification PASS in the main build; general PASS and planar-release PASS WITH 2 ACCEPTED LIMITATIONS without the solar packs; general PASS and bounded PASS in the sanitizer build; the deep repeat is identical in 16 of 16 rows, twice; `solar-cap-1` is refused with exit status 2, as expected. **All 510 rows are identical to those of the eighth job** (391 PASS, 8 FAIL, 111 diagnostics; the 8 are the accepted and historical rows of before), in every compared field (`test_output/axisymmetric_mhd/amhd-stage-b.kVHLOclh-analysis/compare_part1_ninth.out`).
- **With these two jobs step 5 of item 38 is complete.** The result is with the owner (step 6).

**The implementer's forecast, stated in item 38 before any output.** `cap.finer.compression` may fail (about 2.5% against 2% at 45°, if the flank converges at first order), and `cap.finer.normal_speed` may fail on the first scored outputs of an angle. `cap.finer.core` is expected to pass, perhaps close to its gate at 15°. `cap.finer.core_samples` and `cap.finer.odd_even` are expected to pass. A failed row is reported as FAIL; no gate, definition, stencil or sensor parameter is changed because of a result.

**A finding outside item 38, for the owner.** The helper `Worst` of `tests/support/row_writer.hpp` keeps the largest value of a row. A stored value that is not a number is replaced by the next number, although the comment of the helper says that such a value counts as largest. A scored sample has finite values by construction, and no case is known in which a row was judged differently. The helper is not changed, because it serves rows the owner approved; the new functions of item 38 treat a value that is not a number as decisive.

### Second formal stage B run (22 December 2026, with the shock-front switch)

**Outcome: 120 PASS, 3 FAIL of 123 rows; no ERROR, no SKIP; receipt FAIL. Stage B is not qualified.** All 17 rows that the switch added pass. The three failing rows are the three that failed in the first formal run, against unchanged gates: `cap.u16.normal_speed`, `cap.u16.compression` and `cap.u16.face_phase`. Every predecessor of the stop rule passed, the pilot projected the campaign inside its budget, and the campaign of seventeen cases was made inside the run. No gate, row, definition or sensor parameter was changed, and no source file other than Markdown was changed after the run started.

| Item | Value |
|---|---|
| Job | `test_output/axisymmetric_mhd/amhd-stage-b.usqtPnL3` (script `tests/run_stage_b.sh`, from the AMPS root) |
| Started, ended | 22 December 2026, 10:53:01 CST; 19:52:07 CST |
| Revision | `1dfd438956573b8a6c1a6e4e0f576d3069299258`, with the uncommitted library |
| Library code (all files except Markdown) | SHA-256 `10bf4cca04c26a66194d4e36ab011ec783f010a7e7d57dfdcb3a79238b1e58a0` |
| `tests/expected/solar.txt` | SHA-256 `3eb3da4710e862c82bee578457d2c33ac1b33e5c880c7288c786ac8e76c38c7f` (123 rows, 7 diagnostic prefixes; as recorded before any code of the switch) |
| `tests/expected/meridian.txt` | SHA-256 `dfccc9beb02d527b81aeeb7565332be02516d8e06e63703c6c0ce4fd7371cf70` |
| `DECISIONS.md` at the start | SHA-256 `f26c61f51f4891e85ad342876b4d6cfd664b1bc17cccfa6741ff92b74680eed5` (items 1 to 36) |
| Compiler, build | GNU 9.4.0, CMake 3.16.3, Release; build exit 0, 0 warnings; serial (no MPI, no OpenMP) |
| Processors | cores 18, 25 to 29 and 34; four CTest tests at a time; the pilot alone; seven campaign cases at a time |

**Groups of the run.**

| Group | Tests | Result |
|---|---|---|
| `reference` | 55 | all passed |
| `reference-ladder` | 18 | all passed |
| `archive` | 11 | all passed |
| `general` | 14 | all passed; 38 rows PASS; receipt PASS |
| `analysis`, `run2d` (supporting, outside every receipt) | 2, 5 | all passed; the run tests count 198 checks PASS, 0 FAIL, 0 ERROR, 0 SKIP |
| `meridian` (stage A) | 13 | all passed; 72 rows PASS and the 6 accepted limitations FAIL; receipt PASS WITH 6 ACCEPTED LIMITATIONS, as in `amhd-stage-a.3M5o3TCj` |
| `solar` (stage B) | 44 | 42 passed; the scorer `solar.cap-campaign` and `solar.receipt` failed, as they must with FAIL rows; 120 rows PASS, 3 FAIL, 128 diagnostic rows |

**Rows of record, by family.**

| Family | Rows | Pass | Fail | Closest to its gate, or the failing value |
|---|---|---|---|---|
| Reference qualification (`pulse.reference_qualified.*`) | 2 | 2 | 0 | 1.0e-8 against 1e-4 |
| Inputs of the wind and the static control (`wind.*`, `hydrostatic.initial.*`) | 6 | 6 | 0 | cell integrals 2.0e-14 against 1e-12 |
| Boundaries (`boundary.*`) | 7 | 7 | 0 | equator mirror 2.2e-13 against 1e-12 |
| Quiet state (`quiet.*`) | 17 | 17 | 0 | injected energy of the pulse 3.4e-13 against 1e-12 |
| Order of the unsubtracted scheme (`wind.plain.order`, `hydrostatic.plain.order`) | 2 | 2 | 0 | 1.97 against 1.8 |
| Pulse response and order (`pulse.wind.*`, `pulse.hydrostatic.*`) | 8 | 8 | 0 | response 0.22% against 3%; order 2.00 against 1.8 |
| Material (`material.*`) | 4 | 4 | 0 | contact position 0.20 cell against 1 |
| Cap inputs (`cap.deck.*`, `cap.driver.*`, `cap.boundary.*`) | 9 | 9 | 0 | excess energy 0.079% against 0.1% |
| Columns (`columns.*`) | 5 | 5 | 0 | suppression 1.5e-13 against 1e-12; `columns.uniform_null.shock` 4.8e-11 of its gates |
| Tracker (`track.*`) | 14 | 14 | 0 | contact speed 0.63% against 1%; jump residual 2.5% against 5% |
| Cap invariants (`cap.zero_drive.preserved`, `.no_tag`, `cap.ledger` to `cap.outflow.*`, `cap.ordering`, `cap.sheath.moving_volume`, `cap.restart.bitwise`) | 11 | 11 | 0 | heating integral 1.6e-13 against 1e-12; drift of the flux imbalance 3.9e-14 against 1e-12; moving-volume balance 0.054% against 1% |
| Switch in the campaign (`cap.front.odd_even`, `cap.zero_drive.no_switch`) | 2 | 2 | 0 | odd–even measure 8.2e-5 against 1e-3 |
| Switch, unit rows (`switch.*`) | 15 | 15 | 0 | drift of the flux imbalance 4.5e-15 against 1e-12; the ten exact rows read 0 |
| §16 (`cap.u16.*`) | 12 | 9 | 3 | normal speed 2.81% against 2%; compression 5.09% against 2%; face phase 1.45 against 1 |
| Archive (`archive.*`) | 6 | 6 | 0 | caches 5.2e-15 against 1e-12; ledger replay 8.6e-16 against 1e-10 |
| Scope (`scope.*`) | 3 | 3 | 0 | exact rows: 0 violations |
| **All** | **123** | **120** | **3** | |

**Against the first formal run.** All 106 rows of the first formal run have the same status here. 91 of them have the same value as well; the 15 whose value differs are rows of the campaign, which now runs with the switch. 107 of the 156 rows that both jobs hold, diagnostic rows included, are identical in every field except the clock and the identity of the job. The fifteen rows `switch.*` read as in development (DECISIONS item 36, carried out).

**The campaign.** The pilot ran alone: 200 accepted steps on 1,024×256 in 200 s, 5.24e5 cell steps per second, 0.95 GiB of resident memory, 43.5 MB per cut. It projected 32.2 core-hours against 100 and 112.1 GiB against 200. All seventeen cases ended with exit status 0. Their wall times add up to 17.8 core-hours, and the archives hold 117,945,107,757 bytes (109.8 GiB).

| Case | Mesh | Wall time [s] | Case | Mesh | Wall time [s] |
|---|---|---|---|---|---|
| `none-coarse` | 256×64 | 990 | `none-fine` | 1,024×256 | 6,406 |
| `localized-coarse` | 256×64 | 1,000 | `uniform-fine` | 1,024×256 | 8,937 |
| `uniform-coarse` | 256×64 | 991 | `localized-fine` | 1,024×256 | 8,613 |
| `none-mid` | 512×128 | 1,736 | `localized-fine-halfcfl` | 1,024×256 | 10,572 |
| `uniform-mid` | 512×128 | 1,970 | `localized-fine-cadence` | 1,024×256 | 5,608 |
| `localized-mid` | 512×128 | 1,556 | `localized-fine-extended` | 1,087×256 (outer radius extended) | 4,960 |
| `twowave-mid` | 512×128 | 1,614 | `localized-phase` | 769×193 | 2,256 |
| `firstorder-mid` | 512×128 | 1,170 | `noswitch-fine` (control, switch off) | 1,024×256 | 5,114 |
| `noswitch-mid` (control, switch off) | 512×128 | 759 | | | |

**The campaign rows.** The invariants hold through shock formation on every mesh with the switch on: the two ledgers close to 2.7e-14 and 2.2e-14 against 1e-10 (28 arms), the zero-drive runs are preserved exactly (123,863,040 values) and switch no face in any of their six arms, no tag appears without a drive, the tag stays inside its bounds to 6.2e-18, nothing enters at the outer boundary, and the contact lies behind the front in all 102,275 columns examined.

| Row | Value | Gate | Status | Where the largest value is | First formal run |
|---|---|---|---|---|---|
| `cap.front.odd_even` | 8.2e-5 | 1e-3 | PASS | `localized-coarse`, 6,060 s; 1,668 voting outputs of ten arms | no such row; the measure was 2.4e-2 |
| `cap.zero_drive.no_switch` | 0 faces | 0 | PASS | six arms, no marked cell | no such row |
| `cap.u16.front_radius` | 0.66% | 1% | PASS | 45°, 5,160 s | 0.61% |
| `cap.u16.contact_radius` | 0.34% | 1% | PASS | 45°, 9,000 s | 0.33% |
| `cap.u16.normal_speed` | 2.81% | 2% | **FAIL** | 45°, 5,160 s | 2.86%, FAIL |
| `cap.u16.compression` | 5.09% | 2% | **FAIL** | 45°, 10,020 s | 5.00%, FAIL |
| `cap.u16.obliquity` | 1.08° | 2° | PASS | 40°, 7,200 s | 0.96° |
| `cap.u16.sheath_inventory` | 1.90% | 3% | PASS | 40°, 6,120 s | 1.99% |
| `cap.u16.thickness` | 3.26% | 5% | PASS | 45°, 5,160 s | 2.98% |
| `cap.u16.separation` | 1.002 | above 1 | PASS | 40°, 4,980 s | 1.003 |
| `cap.u16.face_phase` | 1.45 of the gates | 1 | **FAIL** | compression 2.91% (40°, 3,900 s); normal speed 2.78% (45°, 4,560 s) | 2.13, FAIL |
| `cap.u16.timestep` | 0.52 of the gates | 1 | PASS | compression 1.04% (40°, 4,440 s) | 0.32 |
| `cap.u16.cadence` | 0.55 of the gates | 1 | PASS | normal speed 1.10% | 0.53 |
| `cap.u16.outer_extension` | 0 | 1 | PASS | identical in every sample | 0 |
| `columns.uniform_null.shock` | 4.8e-11 of the gates | 1 | PASS | sheath inventory 1.4e-12 | 0.19 |
| `cap.sheath.moving_volume` | 0.054% | 1% | PASS | `localized-fine`, interval ending at 7,380 s; 76 intervals | 0.052% |

The eight rows from `cap.u16.front_radius` to `cap.u16.separation` compare 512×128 with 1,024×256 on 193 scored samples. `cap.u16.face_phase` compares 769×193 with 1,024×256 on 383 samples; the three rows after it compare runs on 1,024×256 on 579 or 581 samples; `columns.uniform_null.shock` has 728.

**The failures are FAIL, not ERROR.** Every program ran to its end, every archive is sealed and was read back, and the three rows were evaluated on scored samples by their approved definitions. The first comparison that breaks is again the compression at 45°.

**What the switch did.** It removed the column-to-column pattern, which was mechanism 2 of the first formal run.

| Odd–even measure of definition 1, largest over the voting outputs | With the switch | Without the switch |
|---|---|---|
| `localized-fine` (1,024×256) | 1.3e-5 | 2.4e-2 (`noswitch-fine`, the control of this run; the first formal run gave the same) |
| `localized-phase` (769×193) | 1.6e-5 | 6.2e-3 (first formal run) |
| `localized-mid` (512×128) | 3.2e-5 | 1.2e-3 (`noswitch-mid`, the control of this run) |
| `localized-coarse` (256×64) | 8.2e-5 | not measured |
| `uniform-fine` | 2.4e-13 | 2.7e-3 (first formal run) |
| `uniform-mid`, `uniform-coarse` | 1.8e-13, 7.0e-14 | not measured |

- *The two arms of the uniform drive agree again.* `columns.uniform_null.shock` falls from 0.19 of its gates to 4.8e-11: the full arm and the column arm now differ by 1.9e-13 in compression where they differed by 0.39%.
- *The meshes agree in the core of the drive.* Between 769×193 and 1,024×256 the compression differs by at most 0.76% at 0° and 1.2% at 15°, and the normal speed by 0.89% and 1.3% (63 samples). In the first formal run the compression differed by 4.3% at 0°.
- *How much of the mesh it touches.* The two-wave flux is taken on 0.23% of the face evaluations on 1,024×256 with the localized drive, 0.31% on 769×193, 0.45% on 512×128 and 0.87% on 256×64. It marks 6.0 cells per column of the front on the fine mesh and 7.4 on the middle mesh, and the own cell of a valid tracked front is marked for 92% and 82% of the fronts. No marked cell lies in the mixing layer in any output on 1,024×256 and 769×193; on 512×128 at most 42 do in one output, and on 256×64 at most 53.
- *What it changes in the solution.* The run with the switch and the run without it on 1,024×256 differ by at most 4.9% in compression and 0.49% in normal speed (both at 0° and 10,740 s, where the run without the switch carries the pattern) and 0.043% in front radius. On 512×128 they differ by 2.5%, 0.60% and 0.10%.
- *The controls without the switch reproduce the first formal run.* `noswitch-mid` against `noswitch-fine` gives 0.0286095 in normal speed and 0.049974 in compression, the two failing numbers of the first formal run. No row scores this pair; the numbers are read from the archives by the analysis script `c1`.

**Why the three rows still fail: the flank converges at about first order** (mechanism 1 of the first formal run; DECISIONS item 35 named it as outside the reach of the switch and expected these rows to fail again).

- *Every scored sample of the base comparison lies at 40° or 45°.* The drive has its core inside 25° and its edge at 45°. At 0°, 15°, 25°, 30° and 35° the mesh 512×128 gives no scored sample in any of the 181 outputs, with the switch as without it. At the nose its sheath is 14 to 20 cells thick, and the separation measure stays between 0.72 and 0.79, below the 1 that a scored sample needs. On 1,024×256 the nose is scored from 5,400 s (sheath 28 to 41 cells) and on 769×193 from 8,220 s.
- *At 45° the difference keeps one sign and shrinks with the mesh.*

| At 45°, relative to 1,024×256 | 512×128, mean | 512×128, largest | 769×193, mean | Half time step, largest |
|---|---|---|---|---|
| Compression | +3.2% | 5.1% | +1.1% | 0.34% |
| Normal speed | +1.3% | 2.8% | +0.45% | 0.015% |

  The ratio of the two means is 3.0 for the compression and 2.9 for the normal speed. First-order convergence gives 3.0 for these three meshes and second order 3.9. At 40° the normal speed of 512×128 lies 1.7% above on average (largest 2.1%) and that of 769×193 0.41%, a ratio of 4.1.
- *The cause is in how a captured front is measured where the flow behind it is not uniform.* On the flank the density behind the front falls by about 2% per cell of the fine mesh, and the front itself is spread over about nine cells. The tracker fits its downstream stencils 10 to 20 cells behind the front and extends the fit to the front, so on a coarser mesh the fit starts farther behind the front. Its own measure of this, the downstream fit variation, is 0.09 on 1,024×256, 0.13 on 769×193 and 0.21 on 512×128 at 45° and 10,020 s. At the nose the same measure has a median of 0.02 on 1,024×256, and the meshes agree to about 1%.
- *It is not the time step and not the instability.* Half the time step changes the fine mesh by 0.015% in normal speed at 45°. The pair without the switch fails by the same amounts.
- *`cap.u16.face_phase` now fails on the flank only, between 35° and 45°.* Its largest differences are the compression at 40° (2.9%, at 3,900 s), at 45° (2.7%) and at 35° (2.6%), and the normal speed at 45° (2.8%, at 4,560 s). The two largest fall on the first output in which the coarser mesh is scored at that angle, when the sheath is thinnest. Its five other measures are inside their gates.
- This is a reading of the archives by the implementer. A linear fit of the three meshes at 45° and 10,020 s puts the compression of 1,024×256 about 5% above the value at zero mesh size (3.63 against 3.45); that is an extrapolation and not a measurement.

**What the formal run does not show.** No comparison between two meshes of ratio two inside the cap; no run longer than three hours; nothing in parallel; no rotation.

**Decisions this left for the owner, and what was decided.** DECISIONS item 34 left two questions for this rerun. The owner answered them on 22 December 2026 (DECISIONS item 37): the base comparison must contain samples inside the cap, by a finer pair of meshes whose design is approved first, and the three rows stay FAIL and open until that comparison is in. The design is DECISIONS item 38 (one case `localized-finer` on 2,048×512, one arm; eleven rows `cap.finer.*` and two diagnostic prefixes; about 12 core-hours and 30 GB). **The owner approved it on 22 December 2026. It is implemented, and its formal run is in progress** (see [Finer comparison of the cap](#finer-comparison-of-the-cap-decisions-item-38-implementation-and-development-results-22-december-2026)). The two questions as they were put:

1. *How the three failing rows are recorded.* They are FAIL in the run of record. The owner can leave them open, or accept them as limitations as was done for the six rows of stage A (DECISIONS item 29).
2. *Whether the base comparison must contain samples inside the cap.* With 512×128 as its coarser mesh it cannot. A pair of 1,024×256 and 2,048×512 would have them from about 5,400 s, when 1,024×256 is first scored at 0°. One such case costs about eight times `localized-fine` in time (about 19 core-hours, serial) and four times in storage (about 60 GiB), which fits the budget of the campaign (100 core-hours, 200 GiB; used 17.8 and 109.8). The objection recorded with item 34, that the instability grows faster on a finer mesh, is weaker with the switch: the odd–even measure falls with refinement on the three meshes run (8.2e-5, 3.2e-5 and 1.3e-5). It is not measured on a finer mesh. Its rows and gates would be recorded and approved before any output of it.

**Evidence.** The job directory holds `review.log`, `source-files.sha256`, the configure and build logs, one CTest log per group, `build/results/{general,meridian,solar}/current/` with the row files and receipts, and `build/results/solar/campaign/` with the decks, the logs and the archives of each of the seventeen cases. The analysis above was made after the run from those archives alone, with the scripts and outputs kept in `test_output/axisymmetric_mhd/amhd-stage-b.usqtPnL3-analysis/` (its `README.txt` lists them; `c1` reproduces the two failing numbers of record). The row tables and comparisons are in `test_output/axisymmetric_mhd/part2-stage-b-switch/`: `solar_rows_second_formal.out`, `compare_solar_second_formal.out` and `compare_stage_a_second_formal.out`.

### First formal stage B run (21 December 2026)

**Outcome: 103 PASS, 3 FAIL of 106 rows; no ERROR, no SKIP; receipt FAIL. Stage B is not qualified.** The three failing rows are comparisons of §16: `cap.u16.normal_speed`, `cap.u16.compression` and `cap.u16.face_phase`. Every predecessor of the stop rule passed in this run, the pilot projected the campaign inside its budget, and the campaign was therefore made inside the run. No gate, row or definition was changed, and nothing in the source was changed after the run.

| Item | Value |
|---|---|
| Job | `test_output/axisymmetric_mhd/amhd-stage-b.npw2OynC` (script `tests/run_stage_b.sh`, from the AMPS root) |
| Started, ended | 21 December 2026, 13:16:07 CST; 23:16:51 CST |
| Revision | `1dfd438956573b8a6c1a6e4e0f576d3069299258`, with the uncommitted library |
| Library code (all files except Markdown) | SHA-256 `9b26cb66b99010e2f81d44f88c04e5e89a059c35aec340683cfa11afa20453e7` |
| `tests/expected/solar.txt` | SHA-256 `cde77fab089371b13b250e3fa134ce5b6d8544f08221a0146a9d689295739a69` (as frozen at the approval) |
| `tests/expected/meridian.txt` | SHA-256 `dfccc9beb02d527b81aeeb7565332be02516d8e06e63703c6c0ce4fd7371cf70` |
| `DECISIONS.md` at the start | SHA-256 `aa294e5090f2078a5fb1ccaad36d69053128893be36cd98f57f7ca025a47deed` (items 1 to 33) |
| Compiler, build | GNU 9.4.0, CMake 3.16.3, Release; build exit 0, 0 warnings; serial (no MPI, no OpenMP) |
| Processors | cores 18, 25 to 29 and 34; four CTest tests at a time; the pilot alone; seven campaign cases at a time |

**Groups of the run.**

| Group | Tests | Result |
|---|---|---|
| `reference` | 55 | all passed |
| `reference-ladder` | 18 | all passed |
| `archive` | 11 | all passed |
| `general` | 14 | all passed; 38 rows PASS; receipt PASS |
| `analysis`, `run2d` (supporting, outside every receipt) | 2, 5 | all passed; the run tests count 198 checks PASS, 0 FAIL, 0 ERROR, 0 SKIP |
| `meridian` (stage A) | 13 | all passed; 72 rows PASS and the 6 accepted limitations FAIL; receipt PASS WITH 6 ACCEPTED LIMITATIONS, as in `amhd-stage-a.3M5o3TCj` |
| `solar` (stage B) | 39 | 37 passed; the scorer `solar.cap-campaign` and `solar.receipt` failed, as they must with FAIL rows; 103 rows PASS, 3 FAIL, 50 diagnostic rows |

**Rows of record, by family.**

| Family | Rows | Pass | Fail | Closest to its gate, or the failing value |
|---|---|---|---|---|
| Reference qualification (`pulse.reference_qualified.*`) | 2 | 2 | 0 | 1.0e-8 against 1e-4 |
| Inputs of the wind and the static control (`wind.*`, `hydrostatic.initial.*`) | 6 | 6 | 0 | cell integrals 2.0e-14 against 1e-12 |
| Boundaries (`boundary.*`) | 7 | 7 | 0 | equator mirror 2.2e-13 against 1e-12 |
| Quiet state (`quiet.*`) | 17 | 17 | 0 | injected energy of the pulse 3.4e-13 against 1e-12 |
| Order of the unsubtracted scheme (`wind.plain.order`, `hydrostatic.plain.order`) | 2 | 2 | 0 | 1.97 against 1.8 |
| Pulse response and order (`pulse.wind.*`, `pulse.hydrostatic.*`) | 8 | 8 | 0 | response 0.22% against 3%; order 2.00 against 1.8 |
| Material (`material.*`) | 4 | 4 | 0 | contact position 0.20 cell against 1 |
| Cap inputs (`cap.deck.*`, `cap.driver.*`, `cap.boundary.*`) | 9 | 9 | 0 | excess energy 0.079% against 0.1% |
| Columns (`columns.*`) | 5 | 5 | 0 | `columns.uniform_null.shock` 0.19 of its gates; suppression 1.5e-13 against 1e-12 |
| Tracker (`track.*`) | 14 | 14 | 0 | jump residual 2.5% against 5% |
| Cap invariants (`cap.zero_drive.*` to `cap.outflow.*`, `cap.ordering`, `cap.sheath.moving_volume`, `cap.restart.bitwise`) | 11 | 11 | 0 | heating integral 1.6e-13 against 1e-12; drift of the flux imbalance 3.9e-14 against 1e-12; moving-volume balance 0.052% against 1% |
| §16 (`cap.u16.*`) | 12 | 9 | 3 | normal speed 2.86% against 2%; compression 5.00% against 2%; face phase 2.13 against 1 |
| Archive (`archive.*`) | 6 | 6 | 0 | caches 5.2e-15 against 1e-12; ledger replay 8.6e-16 against 1e-10 |
| Scope (`scope.*`) | 3 | 3 | 0 | exact rows: 0 violations |
| **All** | **106** | **103** | **3** | |

Every one of the 83 rows that had a development result has the same status in the formal run.

**The campaign.** The pilot ran alone: 200 accepted steps on 1,024×256 in 194 s, 5.41e5 cell steps per second, 0.95 GiB of resident memory, 43.5 MB per cut. It projected 28.5 core-hours against 100 and 102.6 GiB against 200. All fifteen cases ended with exit status 0. Their wall times add up to 15.0 core-hours, and the archives hold 107,845,220,741 bytes (100.4 GiB).

| Case | Mesh | Wall time [s] | Case | Mesh | Wall time [s] |
|---|---|---|---|---|---|
| `none-coarse` | 256×64 | 610 | `none-fine` | 1,024×256 | 5,871 |
| `localized-coarse` | 256×64 | 666 | `uniform-fine` | 1,024×256 | 8,525 |
| `uniform-coarse` | 256×64 | 671 | `localized-fine` | 1,024×256 | 8,300 |
| `none-mid` | 512×128 | 1,192 | `localized-fine-halfcfl` | 1,024×256 | 9,895 |
| `uniform-mid` | 512×128 | 1,480 | `localized-fine-cadence` | 1,024×256 | 5,644 |
| `localized-mid` | 512×128 | 1,370 | `localized-fine-extended` | 1,087×256 (outer radius extended) | 4,910 |
| `twowave-mid` | 512×128 | 1,299 | `localized-phase` | 769×193 | 2,211 |
| `firstorder-mid` | 512×128 | 1,211 | | | |

**The campaign rows.** The invariants hold through shock formation on every mesh: the two ledgers close to 2.5e-14 and 2.4e-14 against 1e-10 (26 arms), the zero-drive runs are preserved exactly (123,863,040 values), no tag appears without a drive, the tag stays inside its bounds to 6.2e-18, nothing enters at the outer boundary, and the contact lies behind the front in all 102,270 columns examined.

| Row | Value | Gate | Status | Where the largest value is |
|---|---|---|---|---|
| `cap.u16.front_radius` | 0.61% | 1% | PASS | 45°, 5,160 s |
| `cap.u16.contact_radius` | 0.33% | 1% | PASS | 45°, 9,000 s |
| `cap.u16.normal_speed` | 2.86% | 2% | **FAIL** | 45°, 5,160 s |
| `cap.u16.compression` | 5.00% | 2% | **FAIL** | 45°, 10,260 s |
| `cap.u16.obliquity` | 0.96° | 2° | PASS | 40°, 7,200 s |
| `cap.u16.sheath_inventory` | 1.99% | 3% | PASS | 40°, 6,240 s |
| `cap.u16.thickness` | 2.98% | 5% | PASS | 45°, 5,160 s |
| `cap.u16.separation` | 1.003 | above 1 | PASS | 40°, 4,980 s |
| `cap.u16.face_phase` | 2.13 of the gates | 1 | **FAIL** | compression 4.25% (0°, 10,740 s); normal speed 2.83% (45°, 4,560 s) |
| `cap.u16.timestep` | 0.32 of the gates | 1 | PASS | compression 0.65% |
| `cap.u16.cadence` | 0.53 of the gates | 1 | PASS | normal speed 1.07% |
| `cap.u16.outer_extension` | 0 | 1 | PASS | identical in every sample |
| `columns.uniform_null.shock` | 0.19 of the gates | 1 | PASS | compression 0.39% (60°, 10,680 s) |
| `cap.sheath.moving_volume` | 0.052% | 1% | PASS | `localized-fine`, interval ending at 10,800 s; 77 intervals |

The first eight rows compare 512×128 with 1,024×256 on 193 scored samples. `cap.u16.face_phase` compares 769×193 with 1,024×256 on 384 samples; the three rows after it compare runs on 1,024×256 on 579 or 580 samples; `columns.uniform_null.shock` has 728.

**The failures are FAIL, not ERROR.** Every program ran to its end, every archive is sealed and was read back, and the three rows were evaluated on scored samples by their approved definitions. The first comparison that breaks is the compression at 45°.

**What the base comparison covers.** All 193 scored samples of 512×128 against 1,024×256 lie at 40° and 45°, on the flank where the drive tapers to zero (its core ends at 25° and its edge is at 45°). Inside the cap, at 0°, 15°, 25°, 30° and 35°, no sample is scored in any of the 181 outputs. On 512×128 the tracker finds the front there but either refuses it (`crosses_layer`, the reason seen in the dry run) or the sheath is thinner than the combined extraction widths (`not_separated`). On 1,024×256 the same angles are scored from 3,720 s (35°), 5,400 s (0°), 5,700 s (15°) and 7,620 s (25°); 30° and 60° are never scored on any mesh. The five rows of the base comparison that pass therefore say nothing about the interior of the cap.

**Mechanism 1: the flank converges at about first order** (`cap.u16.compression`, `cap.u16.normal_speed`, and the normal-speed part of `cap.u16.face_phase`). At 45° the compression of 512×128 lies above that of 1,024×256 at every scored time, by 3.2% on average over 95 samples and by 5.0% at most. The mesh 769×193 lies above it by 1.1% on average. The ratio of the two, 2.9, is what first-order convergence gives for these three meshes (3.0; second order would give 3.9). The normal speed behaves alike at 45° (1.1% and 0.40% on average); at 40° it is 1.5% and 0.36%, which is closer to second order. Halving the time step changes neither quantity by more than 0.06%, so this is an error of the spatial resolution. By the same reasoning the finest mesh itself is about 3% from its limit in compression at 45°; this is an estimate. At that angle the front is weak (its compression rises from 2.4 to 3.7 during the run), its normal is inclined by 53° to 62° to the radius, and the flow behind it is far from uniform. The compression difference is above 2% in 75 of the 95 samples at 45° (from 6,360 s to the end) and in 19 of the 98 at 40°. The normal-speed difference is above 2% in five samples: the first three in which the front can be scored at 45° (5,160 s to 5,280 s), the last output at 45° (2.05%), and one at 40° (2.01%).

| At 45°, relative to 1,024×256 | 512×128, mean | 512×128, largest | 769×193, mean | Half time step, largest |
|---|---|---|---|---|
| Compression | +3.2% | 5.0% | +1.1% | 0.06% |
| Normal speed | +1.1% | 2.9% | +0.40% | 0.02% |

**Mechanism 2: the shock front of the full arm is unstable to a column-to-column pattern** (`cap.u16.face_phase`, compression on the axis). On 1,024×256 with the localized drive the density behind the front alternates between neighbouring columns: at 10,800 s, two cells behind the cell of the front, columns 0 to 5 read 3.62, 4.07, 3.60, 4.06, 3.64 and 4.01 (in 1e-16 kg/m³). Next to the axis the tracked compression alternates between about 3.7 and 4.15, and the front position by 0.3 to 0.4 of a cell. Column 0 is a low column, so the sample at 0° reads 3.705 where the mesh 769×193 reads 3.855. The pattern is in the archived density field, not in the tracker.

| Odd–even content of the density behind the front, inside 20° (fraction of the density) | 3,600 s | 7,200 s | 10,800 s |
|---|---|---|---|
| `localized-fine` (1,024×256) | 1.4e-5 | 1.0e-2 | 2.1e-2 |
| `localized-fine-halfcfl` | 2.0e-5 | 8.0e-3 | 1.6e-2 |
| `localized-phase` (769×193) | 4.7e-6 | 3.2e-3 | 7.2e-3 |
| `localized-mid` (512×128) | 2.8e-6 | 3.3e-4 | 1.6e-3 |
| `twowave-mid` (two-wave fluxes) | 1.9e-6 | 7.8e-6 | 3.3e-5 |
| `firstorder-mid` (first order) | 3.8e-7 | 2.5e-6 | 1.6e-5 |
| `localized-coarse` (256×64) | 3.5e-5 | 4.5e-5 | 1.3e-4 |
| `uniform-fine` (uniform drive) | 7.7e-12 | 1.5e-6 | 2.6e-4 |
| `uniform-mid` | 1.7e-13 | 1.3e-11 | 1.2e-10 |
| `uniform-coarse` | 1.6e-14 | 3.0e-14 | 5.2e-14 |

The measure is the root mean square of the five-point alternating difference (1, −4, 6, −4, 1)/16 of the density across the columns, over the ten radial cells that lie 3 to 12 cells behind the front. On the coarser meshes it also holds a part of the smooth lateral variation of the localized drive.

- *It is an instability of the scheme, not a feature of the flow.* With the uniform drive the exact solution does not depend on the polar angle. On 1,024×256 the pattern nevertheless grows from rounding error to 0.03% of the density inside 20° and to 0.2% between 60° and 80°, by a factor of e every 220 to 300 s at first and every 400 to 1,200 s later. It is present at every polar angle and is weakest next to the axis, so it is not an effect of the axis.
- *It belongs to the HLLD pair.* On the same mesh and with the same drive, the two-wave control (`solver=hll`, `induction=uct-hll`) holds 50 times less of it and the first-order control 100 times less.
- *It grows faster on a finer mesh.* With the uniform drive the growth between 3,600 s and 10,800 s is about 17 factors of e on 1,024×256, 6.6 on 512×128 and about 1 on 256×64.
- These are the marks of the odd–even (carbuncle) instability of a strong shock that lies along the mesh, known for Riemann solvers that resolve the contact.

**What this means for the rows that pass.**

- `columns.uniform_null.shock` passes at 0.19 of its gates. Its largest difference, 0.39% in compression at 60°, is this pattern in the full arm: the two arms agree to 1e-6 until 7,200 s, and at 15° the difference then doubles about every 600 s (0.007%, 0.015%, 0.036% and 0.077% at 9,000 s, 9,600 s, 10,200 s and 10,800 s). At that rate it would reach the 2% gate within roughly the next half hour of simulated time. This is an extrapolation and not a measurement.
- A sample at a fixed angle is the weighted mean of two neighbouring columns wherever the angle is not a column centre, and such a mean cancels an alternating pattern. Only the sample at 0° on every mesh, and at 45° on 769×193, takes one column. The comparisons on 1,024×256 (`cap.u16.timestep`, `.cadence`, `.outer_extension`) therefore pass although the two runs they compare carry patterns that differ visibly between 3° and 7° (compression 3.99 against 3.90 in column 9).
- `cap.u16.separation` cannot fail while a scored sample exists, because a sample is scored only when its separation exceeds 1. This follows from its definition in item 30.
- The jump residual of the scored fronts in the frame of the surface has a median of 1.4% to 6.7% at 15° to 45° on 1,024×256 (largest 17.5%, at 45°). On the axis its median is 46% on 1,024×256 and 31% on 769×193, and it reaches 188%. No row of item 30 judges it on campaign output; the three tracker rows that judge it use the manufactured field, where it is 2.5%.

**What the formal run does not show.** No comparison between meshes inside the cap; no run longer than three hours; nothing in parallel; no rotation.

**Decisions this left for the owner, and what was decided.** Three questions were put to the owner with the result. The owner answered them on 22 December 2026 (DECISIONS item 34).

1. *Whether the HLLD pair receives a cure for the odd–even instability in the two-dimensional solver, or stage B is recorded with this limitation.* Decided: it receives a cure, which is designed and approved before any code. The design is the next subsection.
2. *How the three failing rows are recorded.* Decided: they stay FAIL on record until the rerun after the cure. A finer pair of meshes was not chosen: it costs about eight times the present finest case in time and four times in storage, and on it the instability grows faster.
3. *Whether the base comparison must contain samples inside the cap*, which the present meshes and the tracker's stencils do not allow on 512×128. Decided: this waits for the rerun.

**Evidence.** The job directory holds `review.log`, `source-files.sha256`, the configure and build logs, one CTest log per group, `build/results/{general,meridian,solar}/current/` with the row files and receipts, and `build/results/solar/campaign/` with the decks, the logs and the two archives of each of the fifteen cases. The analysis above was made after the run from those archives alone, with the scripts and outputs kept in `test_output/axisymmetric_mhd/amhd-stage-b.npw2OynC-analysis/`. The script that rebuilds the scorer's samples reproduces the sample counts and the failing values of the rows of record to every printed digit.

### Shock-front switch: design (approved on 22 December 2026) and implementation

**Status.** The design is DECISIONS item 35. The implementer proposed it and **the owner approved it on 22 December 2026** ("i approve the design; continue"; recorded at 02:02 CST, before any code of the switch). The inventory `tests/expected/solar.txt` was extended to 123 rows and 7 prefixes right after the approval (SHA-256 `3eb3da47…76c38c7f`), while the library was still the source of the two formal jobs (code digest `9b26cb66…a20453e7`). What the code needed beyond item 35 is recorded in DECISIONS item 31, readings aa and ab, each before the code it concerns was run. **The switch is implemented and has development results only. No result with it is on record.** After this paragraph come the implementation and its development results; after them the design as it was proposed and approved, in which the words "would" describe what the implementation now does.

**Implementation (22 December 2026).** Everything below is development work on source revision `1dfd438` with uncommitted changes; nothing of it is a row of record.

- *Written.* The sensor and the face rule in `src/meridian_solver.cpp`, with the options `shock_switch`, `shock_switch_threshold` and a test hook, and the counters `shock_cells` and `shock_faces`. A second restart layout, `AMHDRST4`, for runs with the switch; a run without it writes the bytes it wrote before. Two optional keys of the deck `solar-cap-1`. The sixth flag bit of the archive. Two columns of the series table and five lines of the manifest. The run matrix with seventeen cases. The scorer's two rows and its diagnostics `cap.switch.`. The test program `tests/test_solar_switch.cpp` for the fifteen rows `switch.*`, written from the recorded fixtures by a separate agent. MANUAL chapter 12 describes all of it.
- *Readings recorded for the owner's review* (DECISIONS item 31): aa, what the code needed beyond item 35; ab, the fixtures of the rows `switch.*`; ac, how the dry run is made and judged. Two points of aa depart from the words of item 35. The row `cap.deck.card` now requires the 40 keys of the card and the two keys of the switch, where item 35 said the row stays as it is. Flag bit 5 is taken from the operator sample of the accepted state at the output time, as bit 4 is, and not from the last evaluation of the step.
- *The library without the switch is unchanged in what was run.* 34 existing tests of the groups `general`, `meridian`, `solar`, `archive` and `analysis` were run on the new source in two development passes, and every one passed. The timing pilot, run with the switch in its deck, projects 33 core-hours and 112 GiB for the seventeen cases, inside the budget of 100 core-hours and 200 GiB. `solar.cap-inputs-deck` passes with its corrected count of keys. The case `twowave-mid` of the development matrix, which states no switch, gives the same odd–even number as on 21 December to seven digits. A rehearsal in a second development tree then ran the whole group `meridian` (13 tests, all passed; its receipt reads PASS WITH 6 ACCEPTED LIMITATIONS, as in the formal jobs) and fifteen short tests of `solar` (all passed). Together with the two passes, 161 rows written in development on the new source (all 92 of `meridian`, 68 of `solar`, 1 of `general`) equal the rows of the first formal stage B job in status, measured value, unit and gate as printed, and 950 of their 951 additional records are equal; the one difference is the count of checks of `cap.deck.card`, 154 against 153, which is the added check that the card resolves to no switch. The four groups of part 1 were rehearsed in the same tree (`general`, `bounded`, `planar-release`, `qualification`: 50 tests, all passed; receipts PASS, PASS, PASS WITH 2 ACCEPTED LIMITATIONS and PASS, as in the formal job). Their 321 rows (38, 65, 48 and 170) equal the rows of the main build of the last formal part-1 job, `amhd-review.ENNQAC3i`, in status, measured value, unit and gate as printed, and so do all 4,340 of their additional records. With the 38 rows of `general` and the 92 of `meridian`, all 130 rows of stage A are thereby equal in development. This is not the comparison of record: the formal part-1 and stage A rows are compared value for value in the formal rerun, which also builds the two further trees of part 1 (without the solar packs, and with the sanitizers).

**First development run of the fifteen rows `switch.*`: 13 PASS, 2 FAIL.** Run twice, by the agent that wrote the program and by the implementer, with the same values. The rows of the first run are kept in `test_output/axisymmetric_mhd/part2-stage-b-switch/dev-rows-first/`.

| Row | Result | Gate |
|---|---|---|
| `switch.sensor.definition`, `.columns` | 0 cells differ from the test's own formula; 23,040 cells in 45 fields and meshes, 1,164 marked | 0 |
| `switch.sensor.quiet_wind` | 0 cells marked; largest σ 0.073 on 256×64, 0.018 on 1,024×256, against ε = 5 | 0 |
| `switch.face.two_wave` | 0 of 12,120 faces differ; 4,736 switched faces at which the two solvers differ | 0 bits |
| `switch.edge.two_wave` | **FAIL: 785 of 6,375 edges** | 0 bits |
| `switch.off.identity`, `switch.planar.symmetry`, `switch.restart.bitwise` | 0 | 0 bits |
| `switch.quiet.preserved` | **FAIL: 35,456 elements** | 0 bits |
| `switch.quirk.hydro`, `switch.quirk.parallel` | 3.3e-7, 1.6e-6 | 0.05 |
| `switch.quirk.ledger`, `switch.quirk.ct_drift` | 1.1e-16, 4.5e-15 | 1e-10, 1e-12 |
| `switch.fault.off` | PASS: 0.515 without the switch, 3.3e-7 with it | defect seen above 0.05 |
| `switch.configuration` | 0 wrong outcomes of 33 | 0 |

- *The slab test agrees with the independent code.* Without the switch this library's HLLD pair gives 0.515 on the odd–even test of the slab; Athena++ gives 0.518 for its HLLD solver on the same test. With the switch the number is 3.3e-7.
- *`switch.edge.two_wave` fails on the wording of its fixture.* All 4,000 edges that touch a switched face carry the two-wave voltage bit for bit. The 785 are edges that touch no switched face; the fixture expects the voltage of a run without the switch there. At second order the stencil of an edge also reads the next face outward along each fan, in its limited slopes, and where that face is switched it reads the two-wave solver's velocity. Every one of the 785 has such a face and no other edge differs; the largest difference is 3.5e-8 V where the largest voltage is 1.6e-3 V. This is how the edges next to a fallback face have always been formed. The row of item 35 reads "every other edge the voltage of its own stencil", which the library does. At first order, where there are no slopes, 0 of 6,375 edges differ from the fixture.
- *`switch.quiet.preserved` fails on the sign of zero.* No element changed its value. 35,456 zeros of the conical flux changed their sign from minus to plus in the first step, and the same elements change in the same runs without the switch. The start state stores −(ψ(i+1,j) − ψ(i,j)), which is −0 for a radial field, and the first induction update gives +0. The first formal run has this on record: `quiet.wind.preserved` reports that the wind is unchanged as numbers and not bit for bit. Against the same run without the switch the run with every face switched differs in 0 bits.
- *An amendment of the two fixtures was put to the owner* (DECISIONS item 31, the entry after reading ab, 03:00 CST): to judge the edges at first order everywhere and at second order where the reference is exact, and the quiet wind on values against the start and on bits against the run without the switch. The gates stay 0, and no production code changes. The alternatives, a library change in each case, were not recommended; the entry gives the reasons. Until the decision both rows stayed FAIL.

**The owner accepted the amendment on 22 December 2026 (DECISIONS item 36: "i accept; continue"). Second development run of the fifteen rows, on the amended test program: 15 PASS.** Only `tests/test_solar_switch.cpp` changed; no library file and no gate. The rows are kept in `test_output/axisymmetric_mhd/part2-stage-b-switch/dev-rows-item36/`.

- `switch.edge.two_wave` reads 0. At first order none of 6,375 edges differs from its expected run, and the two solvers differ at 3,426 of the 4,000 rebuilt edges, so the comparison can fail. At second order none of the 4,000 rebuilt edges differs from the two-wave run and none of the 1,170 edges outside every eight-face stencil differs from the run without the switch. The 1,205 edges that read a switched face only in their slopes are compared with nothing; 785 of them differ from the run without the switch, by at most 3.5e-8 V. That is what the amendment gives up at second order.
- `switch.quiet.preserved` reads 0: no value differs from the start state, no bit differs from the same run without the switch, and the counters hold in all four runs. The 35,456 zeros that change sign are reported. The row no longer states that the start bits are kept.
- The thirteen other rows read as in the first development run. Each of the two rows keeps the number of the first fixture as a record without a vote (785 and 35,456).

**Development matrix with the switch** (`test_output/axisymmetric_mhd/amhd-dev-switch.OQPdjNgT/`; seventeen cases on 64×16 to 256×64, to 10,800 s; not rows of record). Every run ended with exit status 0. The scorer gives the 23 earlier rows the same status as on the development matrix of 21 December, which had no switch (13 PASS, 10 FAIL; these meshes do not resolve the front). `cap.zero_drive.no_switch` reads 0 switched faces. `cap.front.odd_even` reads 2.7e-2 and fails there, on `localized-coarse` with its 16 columns; without the switch the same case read 3.3e-2, and the two-wave control on 128×32, which cannot alternate, reads 2.0e-3. On these meshes the measure sees the smooth lateral shape of the front and not an alternation, so the number says nothing about the gate. The scorer's value and the value of the independent script of the dry run agree to all printed digits on the cases compared. The diagnostics `cap.switch.*` are written for every case. Two of them, the marked cells per tracked front and the share of fronts whose own cell is marked, read nan for the three uniform cases and for `localized-coarse`: the tracker finds no valid front in those arms on these meshes (the row `columns.uniform_null.shock` reads nan for the same reason, with and without the switch), so the two ratios have no denominator. Where fronts are tracked the cell of the front is marked in 80% to 100% of them, with 8 to 10 marked cells within eight rows of it.

**Dry run at the resolution of record** (DECISIONS item 35, order of work, steps 5 and 6; item 31, reading ac; `test_output/axisymmetric_mhd/amhd-dev-switch-dryrun.AcecarDw/`). **Not of record.** Each case runs exactly as the campaign would run it, and only the odd–even measure of definition 1 is taken.

| Case | Mesh | Odd–even measure with the switch | The same case of the first formal run, no switch | Gate |
|---|---|---|---|---|
| `localized-phase` | 769×193 | **1.6e-5** (largest over 151 voting outputs, at 10,800 s over 377 cells) | 6.2e-3 | 1e-3 |
| `localized-fine` | 1,024×256 | **1.3e-5** (largest over 151 voting outputs, at 10,500 s over 499 cells) | 2.4e-2 | 1e-3 |
| `uniform-fine` | 1,024×256 | **2.4e-13** (largest over 151 voting outputs, at 2,640 s over 2,304 cells) | 2.7e-3 | 1e-3 |

- `localized-phase` ended with exit status 0 after 5,381 accepted steps, with no rejected attempt and no fallback of the face solver. 9.7 million of 3.19 billion face solves took the two-wave flux of the switch, 0.31%.
- The two fine cases were started only after `localized-phase` was within the gate, as reading ac says. Both ended with exit status 0 after 7,165 accepted steps in each arm, with no rejected attempt and no fallback of the face solver (2 h 22 min and 3 h 3 min of wall time). In the coupled arm 17.1 million of 7.51 billion face solves took the two-wave flux of the switch in `localized-fine` (0.23%) and 31.0 million in `uniform-fine` (0.41%).
- With the switch the uniform drive stays at rounding level for the whole run: the measure is at most 2.4e-13 over all its voting outputs, where the first formal run had grown to 2.7e-3. In `localized-fine` the measure grows slowly, from 4.5e-6 at 5,400 s to 1.2e-5 at 10,800 s, and stays a factor of about 80 below the gate.
- **Judgment of step 6 (22 December 2026, 06:46 CST; DECISIONS item 31, reading ac, outcome): every case is within the gate, each has 91 voting outputs at or after 5,400 s, and every run ended cleanly. The work does not stop, and step 7, the formal reruns, follows.** No parameter of the sensor was changed. These are development numbers and not rows of record: the row `cap.front.odd_even` is scored only in the formal run, over ten arms.

**Formal reruns on the new source** (DECISIONS item 35, order of work, step 7; started after the judgment of step 6).

- *Part 1, made on the source before the amendment of the test program:* job `test_output/axisymmetric_mhd/amhd-review.HccLFakK/`, 22 December 2026, 06:47 to 07:35 CST, code digest `22181c7b…0f7d`. General PASS, bounded PASS, planar-release PASS WITH 2 ACCEPTED LIMITATIONS and qualification PASS in the main build; general PASS and planar-release PASS WITH 2 ACCEPTED LIMITATIONS in the build without the solar packs; general PASS and bounded PASS in the sanitizer build. The repeat of the deep rows is identical (16 and 16). All 510 rows equal the sixth job, `amhd-review.ENNQAC3i`; see [Provenance](#provenance). The library change of the switch altered no row of part 1. The amendment of item 36 changed one test program of the group `solar` and with it the code digest, so part 1 was run once more after the stage B job, for one digest in both formal jobs (last entry of this list).
- *Stage B, first start, stopped; not a run of record:* job `test_output/axisymmetric_mhd/amhd-stage-b.fS1AVfi6/`, started 22 December 2026 at 07:35 CST on the digest `22181c7b…0f7d`, in which the rows `switch.edge.two_wave` and `switch.quiet.preserved` were judged as reading ab first wrote them. The owner then accepted the amendment (DECISIONS item 36, recorded at 10:49 CST). The implementer stopped the job at 10:49 CST, before its timing pilot and its campaign, so that the formal run is made on the amended source; the directory is kept with a file `STOPPED.txt`. At the stop: build without a compiler warning; passed were the references (55 and 18 tests), the archive (11), `general` (14 tests; receipt PASS), the supporting checks (`analysis` 2 tests, `run2d` 5 tests with 198 checks PASS and none failing) and `meridian` (13 tests; receipt PASS WITH 6 ACCEPTED LIMITATIONS); of the 44 tests of `solar`, 17 had ended, all passed. The group `solar` has no receipt, and none of its rows is used. The 130 rows of stage A in this job (38 of `general`, 92 of `meridian`) are identical to those of the first formal stage B job in every field except the clock and the identity of the job. Against the stage A job `amhd-stage-a.3M5o3TCj` their status, value, gate and location are identical and one additional record differs: `ledger_closure_max` of `balance.axial_field_preserving.ct_drift` reads 0 where the stage A job has 4.5e-17. The first formal stage B job has the same 0, so the difference came with the stage B source and not with the switch.
- *Stage B, made; the run of record:* job `test_output/axisymmetric_mhd/amhd-stage-b.usqtPnL3/`, 22 December 2026, 10:53 to 19:52 CST, with `AMHD_JOBS=4` and the campaign on processors 18, 25, 26, 27, 28, 29 and 34; code digest `10bf4cca…58a0`; inventory of 123 rows (digest `3eb3da47…8c7f`). **120 PASS, 3 FAIL of 123 rows; receipt FAIL.** Its rows, its campaign and the analysis of the three failing rows are under [Second formal stage B run](#second-formal-stage-b-run-22-december-2026-with-the-shock-front-switch). The 130 rows of stage A in this job (38 of `general`, 92 of `meridian`) are identical to those of the first formal stage B job and of the stopped job in every field except the clock and the identity of the job; against `amhd-stage-a.3M5o3TCj` the one additional record named above differs and nothing else (`test_output/axisymmetric_mhd/part2-stage-b-switch/compare_stage_a_second_formal.out`).
- *Part 1, made again on the digest of the run of record:* job `test_output/axisymmetric_mhd/amhd-review.w3VQrGmb/`, 22 December 2026, 19:52 to 20:37 CST, code digest `10bf4cca…58a0`, the digest of the stage B job above. General PASS, bounded PASS, planar-release PASS WITH 2 ACCEPTED LIMITATIONS and qualification PASS in the main build; general PASS and planar-release PASS WITH 2 ACCEPTED LIMITATIONS in the build without the solar packs; general PASS and bounded PASS in the sanitizer build. The repeat of the deep rows is identical (16 and 16), and the incomplete `solar-cap-1` deck is refused with exit status 2, as that script expects. All 510 rows equal the seventh job; see [Provenance](#provenance). **With this job step 7 of item 35 is complete** (DECISIONS item 35, "Outcome of step 7").

**What was added to the analysis of the instability.** Read-only, from the archives of the first formal run; scripts and outputs are in `test_output/axisymmetric_mhd/amhd-stage-b.npw2OynC-analysis/cure-design/`.

- *The pattern is made in the front.* In `uniform-fine` at 10,800 s inside 20° the alternating part of the pressure is 1.2e-2 and 3.8e-3 of the pressure in the two rows of the steep rise and 2.8e-4 two rows behind them. The alternating part of the density is 1.1e-3 two rows behind the rise, 1.3e-4 eight rows behind and 4e-6 twenty rows behind. Followed with the flow, by an estimate from the speeds of the front and of the gas, the value behind the front is about half of what the front made when that material was shocked. The pattern is carried through the sheath and not amplified there.
- *The controls have none.* In `twowave-mid` and `firstorder-mid` the rows of the layer vary smoothly from column to column.
- *An independent code shows the same for its HLLD solver.* Athena++ was run as a black box on its own test of odd–even decoupling (Quirk 1994 in the variant of Hanawa, Mikami & Matsumoto 2008; 128×16 cells, second order). The test's criterion is 0.05, and its regression script exempts HLLD and Roe from it.

  | Flux function of Athena++ | Entropy difference, no field | With a field along the shock normal |
  |---|---|---|
  | HLLD | 0.518 | 0.395 |
  | HLLE (two-wave) | 8.9e-16 | 0 |
  | low-dissipation HLLD | 0.013 | 0.021 |

  Record: `/data/vtenishe/codes/verification/athena/quirk-20261222/`. No Athena++ source is copied into the library.

**The design in short.** The definitions are in DECISIONS item 35.

- *Sensor.* The criterion of Mignone et al. (2012, Appendix B): a cell is flagged when the sum over the two directions of the pressure difference of its neighbours, each divided by the smaller of the two pressures, exceeds 5, and the divergence of the velocity is negative. The threshold 5 is the default of the paper.
- *Switch.* A face takes the two-wave flux when one of its two cells is flagged. The edge voltages and the quiet reference follow the rules that exist for a fallback of the face solver. Faces on the axis and on inflow, outflow and mirror boundaries are never switched.
- *Off by default.* A deck without the two new keys is the card as printed and runs as before, bit for bit.
- *What the sensor would flag, measured on the archives of the first formal run:*

  | Quantity | 256×64 | 512×128 | 1,024×256 |
  |---|---|---|---|
  | Largest sensor value in the quiet wind (threshold 5) | 0.073 | 0.036 | 0.018 |
  | First output with a flagged cell, localized drive | 1,680 s | 1,800 s | 1,860 s |
  | Largest share of faces with a flagged cell, localized drive | 1.34% | 0.71% | 0.36% |
  | The same, uniform drive | 2.73% | 1.37% | 0.68% |

  At the formed front the sensor value is 55 to 144, and two to three cells of the front are flagged in each column that has a shock. The reverse shock behind the contact is flagged as well.

**Rows and gates of the proposal.** 17 named rows and one diagnostic prefix are added to the group `solar`, which would then hold 123 named rows and 7 prefixes.

| Rows | What they judge | Gate |
|---|---|---|
| `switch.sensor.definition`, `.columns`, `.quiet_wind` | The flagged cells against the test's own evaluation of the formula; column mode; nothing flagged in the quiet wind | exact |
| `switch.face.two_wave`, `switch.edge.two_wave` | Switched faces and their edges carry the two-wave flux and voltage, all others their own | bit for bit |
| `switch.off.identity`, `switch.quiet.preserved`, `switch.planar.symmetry`, `switch.restart.bitwise` | No effect when off; the quiet wind stays unchanged when every face is switched; a planar shock stays planar; restart | bit for bit |
| `switch.quirk.hydro`, `switch.quirk.parallel` | The odd–even test above, run with this library and the switch | 0.05 |
| `switch.quirk.ledger`, `switch.quirk.ct_drift` | Conservation and the flux sum of a cell in that run | 1e-10, 1e-12 |
| `switch.fault.off` | Fault row: without the switch the same test exceeds 0.05 | passes when the defect is seen |
| `switch.configuration` | The keys and every refusal | exact |
| `cap.front.odd_even` | Alternating part of the density behind the front, largest over ten arms and all outputs | 1e-3 |
| `cap.zero_drive.no_switch` | Switched faces in the arms without drive | 0 |

- *The gate of 1e-3 is a choice:* one tenth of the smallest gate of §16, so that the alternation cannot move a sample from one column by more than that.
- *The same measure on the first formal run, which has no cure:* 3.2e-4 on `localized-coarse`, 1.2e-3 on `localized-mid`, 6.2e-3 on `localized-phase`, 1.7e-2 to 2.4e-2 on the four fine arms, 2.7e-3 on `uniform-fine`, and 2.8e-5 and 6.4e-5 on the two-wave and first-order controls. The row would have failed on seven of its ten arms.
- *The campaign* gains two control arms without the switch, `noswitch-mid` and `noswitch-fine`: about 2.7 core-hours and 20 GB more, for about 18 core-hours and 128 GB in all.

**What an approval would accept beyond the rows.** The runs of record of stage B would use the HLLD pair with the switch, where the proposal names the HLLD pair. The decks of record would be the card with two keys added. The archive gains a flag bit. A dry run on `localized-phase`, `localized-fine` and `uniform-fine` precedes the formal run, judged by the new measure alone and not of record; if it exceeds 1e-3 the work stops and the owner is asked. Whether term 5 of DECISIONS item 20 ("`shock-layer` stays off … and is not extended to two dimensions") was meant to exclude a second device that acts at shocks is for the owner to say.

**What the proposal does not address.** The first-order convergence on the flank of the shock, which is the cause of the three failing rows: they are expected to fail again. And one risk: the paper pairs the two-wave flux with a more diffusive limiter and presents the pair as a safeguard, not as a cure of this instability. That the flux alone is enough rests on the two-wave control, on the place of the pressure alternation, and on the remedy of Quirk (1994). The dry run tests it.

### How stage B was built (development record)

**Authority.** DECISIONS item 30, approved by the owner on 20 December 2026 (recorded at 13:37 CST, before any stage B code). The gates, the 106 expected rows and the 6 diagnostic prefixes are frozen there. A failed row is reported as FAIL; no gate changes because of a result. Item 31 records, each before the code it concerns was run, how the places that item 30 leaves open are read (readings a to z; reading w has three amendments made after development runs and reading y three additions, and they and readings y and z are for the owner's review). Item 32 is the owner's decision of 20 December 2026 on three measures; it changes no gate. Item 33 is the owner's decision of 21 December 2026 on the jump residual of three tracker rows and on a development run of the small matrix through shock formation; it changes no gate either.

**Frozen before any code.**

| Item | State |
|---|---|
| Row inventory `tests/expected/solar.txt` | Written by script from the list of item 30 right after the approval: 106 named rows (all expected PASS) and 6 `DIAGNOSTIC` prefixes. SHA-256 `cde77fab089371b13b250e3fa134ce5b6d8544f08221a0146a9d689295739a69` |
| Record of the approval | `test_output/axisymmetric_mhd/part2-stage-b/approval-record.txt`, with copies of the inventory and of DECISIONS as approved. At that moment the inventory was the only non-Markdown file that differed from the source of the formal jobs `amhd-review.kAueQdZq` and `amhd-stage-a.3M5o3TCj` |

**Order of work** (term 2 of DECISIONS item 20: a reference is built and checked before the solver it judges).

| Step | Content | State on 20 December 2026 |
|---|---|---|
| B1 | References R1 to R4 (radial gas dynamics with gravity and heating; driver integrals; manufactured front and contact; closed forms of the wind, the static profile, the heating and the potential moments), each with its own qualification | Written (`reference/radial`, `reference/solar`, `reference/manufactured`). Their 22 unit tests pass in the development build (the long `production_ladder` test was not in that run). The two qualification rows pass in development |
| B2 | Solver: quiet-state interface (design A, phase DP1a), gravity through the potential moments, heating, the three new boundary kinds, column mode with lockstep, the boundary audit, the new fault controls | Written. Its rows pass in development |
| B3 | Packs `wind` and `cap`; the deck `solar-cap-1`; `amhd-run --compare-columns`; run labels | Packs and deck layer written; their rows pass in development. The cap path of `amhd-run` is written (`apps/run_solar.cpp`, DECISIONS item 31, reading v) and was tried by hand: one arm, the lockstep pair, a resumed run that reproduces the uninterrupted one bit for bit, and four refusals. The three `scope.*` rows are written (`tests/test_solar_scope.cpp`, with a second build tree that has the solar packs off) and pass in development. The run tests of the program count 198 checks on the present source, one more than in the formal stage A job, and all pass |
| B4 | Shock and contact tracker; §16 scoring; the `cap.layer.` diagnostics | Tracker and its 14 rows written (`analysis/ideal_jump`, `analysis/meridian_tracker`, `tests/test_solar_tracker.cpp`): all 14 pass in development since the owner's decision of item 33 (below). `cap.restart.bitwise` is written in a program of its own (`tests/test_solar_restart.cpp`, item 31, reading x) and passes in development. The measures of §16 are written as an analysis module (`amps_mhd/analysis/cap_metrics.hpp`: values at the fixed angles, sheath inventories with the layer variants, the difference of two runs, the mass balance of the moving sheath), and the scorer of the campaign writes the other 23 rows and the diagnostics from the archives (`tests/test_solar_campaign.cpp`; item 31, reading y with two additions). In development the scorer met scored samples only in the dry run of 21 December 2026 (40 samples on 256×64). In the formal run of 21 December 2026 its comparisons have 193 to 728 scored samples each (above) |
| B5 | Series archive written from the solver, with the two surface tables | Written (item 31, reading w, with three amendments): the recorder `amps_mhd/meridian_series.hpp`, the region classifier `amps_mhd/analysis/region_map.hpp`, the source identity of the build, and the archive of every arm in the cap path of `amhd-run`. The inspection tool has the new mode `amhd-inspect --replay-ledger`, which re-adds the ledger from the archive alone (archive package, with its own test `archive.replay_ledger`; the 11 tests of the package pass). The six `archive.*` rows pass in development |
| B6 | Group `solar` wired against the frozen inventory; predecessor check; 200-step timing pilot; cap campaign; formal script; rerun of part 1 and stage A on the stage B source | Written, and run formally on 21 December 2026 (above). The group `solar` now holds every test program of the 106 rows. Its last three tests are the timing pilot (`solar.cap-pilot`, reading z), the step that makes the campaign (`solar.cap-campaign-run`: it applies the stop rule and the pilot's budget rule, then runs the fifteen cases with `tests/run_cap_campaign.sh`) and the scorer (`solar.cap-campaign`). The formal script is `tests/run_stage_b.sh`; it repeats the references, the archive, `general` and stage A on the same source. Until 21 December 2026 three predecessors failed in development and the step held the campaign back; since the owner's decision of item 33 every predecessor passes. The campaign is made inside the formal run. **The first formal stage B run was made on 21 December 2026** (job `amhd-stage-b.npw2OynC`, script `tests/run_stage_b.sh`, seven processors, four CTest tests at a time): every predecessor passed, the campaign ran, and three of its rows fail (above). The rerun of part 1 on the stage B source followed it (`amhd-review.ENNQAC3i`; every row identical to the fifth part-1 job) |

**Rules that bind the cap campaign** (item 30, additions): it is not run if a predecessor row is FAIL, ERROR or SKIP, and it starts without a question only if the timing pilot projects at most 100 core-hours and 200 GiB. In either case the implementer reports and waits. Every `track.*` row is a predecessor. Until 21 December 2026 three of them failed and held the campaign back; since the owner's decision of item 33 all fourteen pass in development.

**Rows of record:** PASS 103, FAIL 3, ERROR 0, SKIP 0 of 106 (formal run of 21 December 2026, above).

**Development results, by family, before the formal run** (latest scratch run of each row; several were produced before later source changes; the formal run above supersedes all of them).

| Family | Rows | Pass | Fail | No result | Closest to its gate |
|---|---|---|---|---|---|
| Reference qualification (`pulse.reference_qualified.*`) | 2 | 2 | 0 | 0 | 1.0e-8 against 1e-4 |
| Inputs of the wind and the static control (`wind.*`, `hydrostatic.initial.*`) | 6 | 6 | 0 | 0 | cell integrals 2.0e-14 against 1e-12 |
| Boundaries (`boundary.*`) | 7 | 7 | 0 | 0 | equator mirror 2.2e-13 against 1e-12 |
| Quiet state (`quiet.*`) | 17 | 17 | 0 | 0 | injected energy of the pulse 3.4e-13 against 1e-12 |
| Order of the unsubtracted scheme (`wind.plain.order`, `hydrostatic.plain.order`) | 2 | 2 | 0 | 0 | 1.97 against 1.8 |
| Pulse response and order (`pulse.wind.*`, `pulse.hydrostatic.*`) | 8 | 8 | 0 | 0 | response 0.22% against 3%; order 2.00 against 1.8 |
| Material (`material.*`) | 4 | 4 | 0 | 0 | contact position 0.20 cell against 1 |
| Cap inputs (`cap.deck.*`, `cap.driver.*`, `cap.boundary.*`) | 9 | 9 | 0 | 0 | excess energy 0.079% against 0.1% (256×64) |
| Columns (`columns.*`) | 5 | 4 | 0 | 1 | suppression 1.5e-13 against 1e-12 |
| Tracker (`track.*`) | 14 | 14 | 0 | 0 | jump residual 2.5% against 5% (512×128) |
| Cap invariants (`cap.zero_drive.*` to `cap.outflow.*`) | 11 | 1 | 0 | 10 | `cap.restart.bitwise`: 0 differing values; the other ten need the campaign |
| §16 (`cap.u16.*`) | 12 | 0 | 0 | 12 | need the campaign |
| Archive (`archive.*`) | 6 | 6 | 0 | 0 | caches 5.2e-15 against 1e-12; ledger replay 8.6e-16 against 1e-10 |
| Scope (`scope.*`) | 3 | 3 | 0 | 0 | exact rows: 0 violations |
| **All** | **106** | **83** | **0** | **23** | |

The row without a result in the family "Columns" is `columns.uniform_null.shock`, which needs the campaign. Diagnostic rows without a vote: the two modes of the pulse differ by 3.8e-5 (wind) and 2.8e-8 (static control) of the response on 1,024×256.

**The driven boundary on the three cap grids** (`cap.boundary.*`, localized drive to 3,660 s, against the exact integrals of R2; gate 0.1%):

| Grid | Steps | Excess mass | Excess energy | Parcel mass |
|---|---|---|---|---|
| 256×64 | 827 | 0.026% | 0.079% | 0.025% |
| 512×128 | 1,660 | 0.0065% | 0.020% | 0.023% |
| 1,024×256 | 3,325 | 0.0016% | 0.0049% | 0.0098% |

No step was rejected and no face fell back on any grid. The run on 1,024×256 took 2,064 s on one loaded core.

**The tracker on the manufactured field** (R3, 61 cuts at 60 s; gates are half of each §16 limit):

| Row | 512×128 | 1,024×256 | Gate | Development status |
|---|---|---|---|---|
| `track.shock.position` | 0.077% of the radius | 0.023% | 0.5% | PASS |
| `track.shock.normal` | 0.044° | 0.021° | 1° | PASS |
| `track.shock.speed` | 0.53% | 0.13% | 1% | PASS |
| `track.shock.compression` | 0.17% | 0.12% | 1% | PASS |
| `track.shock.obliquity` | 0.043° | 0.020° | 1° | PASS |
| `track.contact.position` | 0.0076% | 0.0037% | 0.5% | PASS |
| `track.contact.speed` | 0.63% | 0.37% | 1% | PASS |
| `track.jump.conservation` | 2.5% | 0.64% | 5% | PASS (judged in the frame of the surface, item 33) |
| `track.jump.roots` | 6.2e-15 | | 1e-8 | PASS |
| `track.admission.classes` | 9 of 9 cases | | all | PASS |
| `track.refused.missing_side`, `track.refused.folded_front` | as constructed | | exact | PASS |
| `track.fault.through_jump`, `track.fault.same_plateau` | 128 of 128 columns break the invariant with each defect, none without | | | PASS |

Every one of the 23,424 front points and 23,424 contact points was resolved, classed as a fast shock, and given an ideal root.

**How the jump residual is judged (owner's decision of 21 December 2026, DECISIONS item 33).** Three normalisations of the jump residual are computed. Until the decision the first was judged, as reading t of item 31 had recorded it, and three rows failed: `track.jump.conservation` and the two fault rows, whose invariant already broke on the clean field. The mechanism was the quotient, not the tracker: in the laboratory frame the upstream energy operands of this shock are 34 times smaller than the downstream ones, so an error δV of the tracked speed appeared as about 34 δV/V, and the 5% gate asked for the speed to 0.15%, seven times tighter than the speed gate. The implementer recommended the third normalisation, the owner accepted it, and it is now the judged one. The gate of 5% is unchanged, and the other two stay in the extra columns of the rows.

| Normalisation of the jump residual | 512×128, clean | 1,024×256, clean | With the fit taken through the jump (512×128, 1,800 s) |
|---|---|---|---|
| Laboratory frame, smaller of the two side scales (judged until item 33; now reported) | 22% | 5.1% | 14%; 73 of 128 columns above 5%; 10 of 128 on the clean field |
| Laboratory frame, largest operand of either side (the normalisation of the part 1 reference; reported) | 0.55% | 0.14% | 7.4%; 14 of 128 columns above 5% |
| **Frame of the surface, over the larger flux (the form of the older radial screen that §13 retains; judged)** | 2.5% | 0.64% | 30%; 128 of 128 columns above 5%; none on the clean field (worst 0.76%) |

The recommendation was the implementer's own and was made after the numbers were seen; it is not independent. What the decision gives up is the 34-fold sensitivity of this row to the tracked speed; the speed stays bounded by `track.shock.speed` at 1%. The change is in the test program alone: the tracker computes all three numbers and judges none.

**The archive written from the solver** (development, 20 December 2026). The cap path of `amhd-run` writes one series `amhd-series-1` per arm and publishes it when the invocation ends.

| Row | Development result | Gate |
|---|---|---|
| `archive.solver.roundtrip` | Every source of truth of 31 cuts bit for bit against a second run made in the test; largest cache difference 5.2e-15 (pressure) | no bit differs; caches ≤ 1e-12 |
| `archive.solver.psi_paths` | 2.2e-15 over 507,904 corners | ≤ 1e-12 |
| `archive.solver.complete_epochs` | 0 failed checks of 10: a run stopped after three outputs has four cuts; a killed run leaves one partial directory that the reader and `amhd-inspect` refuse | 0 |
| `archive.fault.rejected_state` | 0 failed checks of 10: the state left by a step whose nine attempts were rejected is refused as a generation conflict; the series then takes a further cut and holds the three accepted ones | 0 |
| `archive.solver.replay` | 8.6e-16: the largest closure of 600 evaluated (30 intervals; the domain in both ledgers and the fixed sector; worst in the raw polar momentum of the domain); booked inventories and summed arrays agree exactly | ≤ 1e-10 |
| `archive.solver.energy_convention` | 0 failed checks of 6: pressure recovered with the potential within 5.2e-15, without it off by at least 0.60; the checkpoint restores with its own options and is refused without gravity, the refusal naming the stored-energy convention | 0 |

- The first development run of the roundtrip row failed on one cache: the test added the four face fluxes of `div_B` in another order than the solver and the reader do, and the four cancel to rounding. The order is now part of the recorded definition of that cache and the test follows it. Gate and measure are unchanged (item 31, first amendment of reading w, for the owner's review).
- The first development run of the energy-convention row failed on a check the test had added beyond the recorded definition: it expected the refusal to hold the letters GM, while the solver compares the stored-energy convention first and names that. The check now asks for the convention by name. The five recorded checks, the measure and the gate are unchanged (item 31, third amendment of reading w, for the owner's review).
- The closure of the ledger replay is the change of the summed array less the booked transfers, over the sum of the absolute cell values of both cuts and of the absolute transfers. This is the scale of the solver's own ledger (DECISIONS item 25).
- The region classifier has a unit test written from its rules by a separate agent (`tests/test_region_map.cpp`, CTest `analysis.region_map`, outside every receipt). It found two defects, which are corrected, and one place that reading w left open (second amendment of reading w). Its 487 checks pass.
- No row judges the region codes, the validity mask, the flags or the two surface tables. They have been produced only for the first minutes of a driven run, before a shock exists.

**The campaign programs** (development, 20 December 2026).

- *Timing pilot* (not of record; 200 accepted lockstep steps of the localized comparison pair on 1,024×256, one output):

  | Measured | Value |
  |---|---|
  | Cell steps per second (both arms counted) | 5.45e5 |
  | Steps per simulated hour at the start of the drive | 1,987 |
  | Peak resident memory | 0.95 GiB |
  | Bytes of one cut of one arm | 43.5 MB (166 bytes per cell) |
  | Projected serial time of the fifteen cases | 28 core-hours against a budget of 100 |
  | Projected archives | 103 GiB against a budget of 200 |

  The projection uses three times the pilot's steps per simulated second for the whole run, because the step shortens when the drive peaks (2.5 times on 256×64; item 31, reading z). Both figures are inside the budget of item 30, so the budget rule would not hold the campaign back.
- *Stop rule.* With the rows of a group that lacks a predecessor, the step that makes the campaign runs nothing and the scorer writes its 23 rows as SKIP with the predecessor named. Both were tried.
- *Development matrix.* The fifteen cases on 64×16, 128×32, 256×64 and 193×49 were run to 300 s and scored, to exercise the programs (second addition to reading y; not rows of record). The eight rows that need no shock were evaluated: zero-drive change 0, ledgers 3.5e-16 (domain) and 1.2e-16 (sector), drift of the flux imbalance 1.8e-15, heating integral 4.9e-16, tag excursion 4.7e-18, no incoming cell at the outer boundary. The fifteen rows that need both surfaces found no scored sample in 300 s and were written as FAIL, which is what the scorer must do with such a run.
- *Dry run through shock formation* (21 December 2026; development output, authorized by the owner in DECISIONS item 33; not rows of record). The fifteen cases of the development matrix were run to the full 10,800 s and scored. Output: `test_output/axisymmetric_mhd/amhd-dev-dryrun.uX8TrMBy` (6.6 GB).
  - *Runs.* All fifteen ended with exit status 0, in 35 minutes on four cores. A case took 5 to 12 minutes whatever its mesh: the time goes into writing 181 cuts per arm to disk, not into stepping.
  - *Scored.* 60 rows: 12 PASS, 11 FAIL, 37 diagnostics, no ERROR.
  - *Invariants through shock formation, all inside their gates:* zero-drive change 0; ledgers 2.5e-14 (domain) and 2.1e-14 (sector) against 1e-10; drift of the flux imbalance 1.1e-14 against 1e-12; heating integral 4.6e-14 against 1e-12; tag excursion 4.9e-18 against 1e-13; no incoming cell at the outer boundary; inner radius, material boundary and front in order in all 485 columns that have both.
  - *A shock forms and is tracked.* On 256×64, the finest mesh of this matrix and the coarsest of the run matrix, 40 samples are scored, all between 37° and 46° and from 5,640 s on. The three variation rows were computed on them: half the Courant number 0.026, output every 30 s 0.50, extended outer radius 0, each as a fraction of its limit.
  - *The eleven FAIL rows have no scored sample:* the nine rows of the base comparison (128×32 against 256×64) and of the phase mesh (193×49), the uniform null of the columns, and the moving-volume balance. That is what the scorer must write for a comparison without a sample.
  - *Mechanism.* The front is found, and refused with the status `crosses_layer`. Behind the front layer the tracker needs 13 cells that belong to neither layer (margin 2, four-cell set, gap 1, six-cell set; reading t of item 31). On the axis of the 256×64 run the sheath between the material boundary and the front is 9 cells thick at 7,200 s and 11 at 10,800 s, and the two layers take more than half of it. On the flank the sheath is 25 to 30 cells thick and the front is resolved. With the uniform drive and in the column arm the sheath is thin at every angle, and no front is resolved.
  - *What this implies for the campaign (an estimate from these numbers, not a result).* The number of cells in the sheath doubles with each mesh: about 18 to 22 on the axis of 512×128, where the 13 free cells would exist only late in the run, and 36 to 44 on 1,024×256. The base comparison judges the samples that are scored on both of these meshes, so it should have flank angles through much of the run and the angles inside the cap late or not at all. `cap.sheath.moving_volume` needs every column of the 35° sector with both surfaces and limits in consecutive cuts on 1,024×256, and `columns.uniform_null.shock` needs scored samples with the uniform drive on that mesh. Whether those exist is not known before the campaign is run. A row without a scored sample is FAIL.
  - *What this does not show.* The base comparison and the moving-volume balance still have not met a scored sample. Nothing in the tracker, the scorer or a definition was changed because of this run.
- *Unit test of the measures.* `tests/test_cap_metrics.cpp` (CTest `analysis.cap_metrics`, a supporting test outside every receipt) was written from the rules of `cap_metrics.hpp` by a separate agent, and no expectation in it is formed by calling the module: closed forms of spherical geometry, hand-computed numbers, and mass conservation of a moving control volume. Its first run met 420 of 422 checks. The two it missed were a wrong sentence of the header (it asked for limits and a normal in the column beyond the conical face, where reading y uses only the two radii); the arithmetic was right. The header was corrected and four places the test showed to be open were closed (third addition to reading y, recorded before the change): an angle on a column centre takes that column alone, negative widths and malformed stencils are refused, polar faces outside 0 to 180° are refused, and unfilled layer values are NaN. The test now meets 442 of 442 checks. Thirty deliberately broken copies of the module made by the agent, and five more for the new rules, each failed at least one check.
- *A defect of the test wiring, found by the documentation agent and corrected.* The two campaign tests named `solar.receipt` among the tests that must run before them, while the receipt waits for every test of the group: a cycle, which made CTest refuse the whole group `solar`. The formal script would have stopped at that step. The two tests of the group's fixture are now left out of that list. The order of all 39 tests of the group was then checked with every command replaced by a no-op, and the two campaign tests were run through CTest on a group without predecessors (the step passed without running anything; the scorer wrote 23 SKIP rows; the receipt failed, as it must).
- *What this does not show.* No driven run has passed shock formation on a mesh of the run matrix finer than 256×64, so the base comparison, the layer diagnostics and the moving-volume balance have never been applied to solver output; the dry run of 21 December 2026 above took the variation rows through 40 scored samples on 256×64, and the base comparison and the moving-volume balance are covered by the unit test alone. The unit test shows that the arithmetic follows its rules. It does not show that the tracker supplies correct surfaces in a driven cap.

**Production changes made during stage B development**, each recorded in item 31 before the changed code was run: where the polar geometric source is evaluated (reading k), the findings of the first runs (reading o), and the tracker's time fits for the speeds (reading u).

**Regression of stage A on a stage B snapshot** (development, 20 December 2026): the group `meridian` and the five `run2d` tests were run from a snapshot of the source taken during stage B, before the tracker and the cap path of `amhd-run`. All 92 rows of the group (78 scored, 14 diagnostic) have the status, the value and the location of the formal job `amhd-stage-a.3M5o3TCj`. It does not cover the present source; the formal rerun of part 1 and stage A on the final stage B source is owed (B6).

## Summary of part 1

The default scheme `hlld2` passes every mandatory row. Two of its rows fail and are held as **accepted limitations** by the owner's decision (DECISIONS item 19): the qualified scope is smoothly driven shocks and contacts, and a shock started from a jump in the initial data is outside it. The release receipt therefore reads "PASS WITH 2 ACCEPTED LIMITATIONS". It is not a clean pass.

| Method | Standing | Rows that FAIL (on record) |
|---|---|---|
| `hlld2`, the default (HLLD, MC-limited primitives, SSP-RK2, cellwise timestep) | Goes forward for the qualified scope; every mandatory row PASS | Accepted limitations, §10 deep local of the step-started shocks: PMHD01 **0.0814**, PMHD02 **0.0326** (gate < 0.015, unchanged) |
| `hlld2+shock-layer`, the same scheme with the opt-in flux correction | Experimental; no release vote | §10 bounded convergence ratio: PMHD01 **1.026**, PMHD02 **1.039** (gate < 0.95). Its deep local rows are 0.00065 and 0.00023 |

Consequences:

- `hlld2` is **VERIFIED for smoothly driven shocks and contacts**; step-started shocks are a stated limitation;
- the part-1 planar gate is met for that scope;
- part 2 was granted afterwards in two stages (DECISIONS item 20); see [Part 2, stage A](#part-2-stage-a-receipt-pass-with-6-accepted-limitations);
- nothing is committed.

Results by group:

- **Passing:** the §9.2 sudden piston, the §9.3 smoothly driven piston, the §10 contact and refusal cases, the integral, position, conservation and boundary rows of §10, the §7 degeneracy exercise and every unit test.
- **Failing on record:** the two accepted limitations of `hlld2`, the two convergence-ratio rows of the experimental method, and the two required historical failures.
- **Reproduced:** the historical first-order HLL replay reproduces the archived E1 failure to 3 × 10⁻¹¹.
- **Unchanged physics:** all 321 rows of the fourth formal job (`amhd-review.Q7wTbphR`) are reproduced in the fifth with identical status, measured value and location, and the fifth has no other row. The fourth reproduced all 319 rows of the third (`amhd-review.wem0CIe6`) and added two rows, `uct` in `general` and in `bounded`, both PASS. The third job in turn reproduced all 319 rows of the second: 272 in the same group, and the 47 rows of `hlld2+shock-layer` after their move to `qualification`.

## Capability labels

| Capability | Label | Reason |
|---|---|---|
| Planar face kernels (HLL, HLLD), planar column, planar pack, analysis, references | **VERIFIED** for the tested scope | All unit, column, piston and degeneracy gates pass |
| Second-order HLLD planar scheme `hlld2` (default) | **VERIFIED** for smoothly driven shocks and contacts | Every mandatory row of the revised set passes (DECISIONS item 19) |
| `hlld2` on a shock started from a jump in the initial data | **Outside the qualified scope** (accepted limitation) | `hlld2.PMHD01.deep.local` and `hlld2.PMHD02.deep.local` **FAIL** on record: 0.0814 and 0.0326 against 0.015 |
| Opt-in flux correction `shock-layer`; method `hlld2+shock-layer` | **EXPERIMENTAL**, no release vote | `hlld2+shock-layer.PMHD01.bounded.convergence` and `hlld2+shock-layer.PMHD02.bounded.convergence` **FAIL**. Its 18 unit rows pass. Tested on isolated plane fast shocks only; no test it was not tuned on |
| P4 fluid package, planar part | **gate met** for the qualified scope, with two accepted limitations | `planar-release` receipt: PASS WITH 2 ACCEPTED LIMITATIONS |
| Part 2, stage A (meridian geometry, constrained transport, two-dimensional update, restart, balance, ring, axial wave) | **gate met with six accepted limitations; the label stays EXPERIMENTAL** | `meridian` receipt of the current formal run: PASS WITH 6 ACCEPTED LIMITATIONS, 72 PASS and 6 FAIL of 78 rows (DECISIONS item 29). Not a clean pass. The implementer has not raised the label: six gates fail on record, and the manifests of the two-dimensional path of `amhd-run` say EXPERIMENTAL |
| Stage A: second-order convergence of smooth waves on the mesh pair 64×128 to 128×256; total angular momentum of the torsional wave within 0.1% on 256×512 | **Not demonstrated** (accepted limitations) | `wave.loop.order.plus`, `wave.loop.order.minus`, `wave.torsional.order`, `wave.fault.wrong_emf_sign`, `wave.fault.no_lever_arm` and `wave.torsional.angular_momentum` **FAIL** on record |
| Stage A: two-dimensional path of `amhd-run`; archive `amhd-series-1` | **EXPERIMENTAL** | Their checks pass (197 and 10 of 10) but are outside every receipt group; the solver does not write the archive; nine choices of DECISIONS item 28 await the owner |
| Part 2, stage B (wind, cap, matched columns, tracking) | **EXPERIMENTAL; not qualified** | Gates and expected rows approved by the owner on 20 December 2026 (DECISIONS item 30); inventory `tests/expected/solar.txt` frozen (106 rows, 6 prefixes). First formal run on 21 December 2026: 103 PASS, 3 FAIL, receipt FAIL; see [Part 2, stage B](#part-2-stage-b-in-progress). Every capability of stage B stays EXPERIMENTAL |
| Coupled serial qualification, controlled production, parallel execution, SEP coupling | **SKIP — predecessor not available** | Part 2 is not complete |
| Linking into AMPS applications | **DISABLED** | Not authorized under the part-1 grant (§3.5, rows 01 and 11) |

## Receipts of the formal run

| Group | Receipt | Rows | PASS | FAIL | ERROR | SKIP | DIAGNOSTIC | Notes |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `general` | **PASS** | 38 | 38 | 0 | 0 | 0 | 0 | none |
| `bounded` | **PASS** | 65 | 65 | 0 | 0 | 0 | 0 | none |
| `planar-release` | **PASS WITH 2 ACCEPTED LIMITATIONS** | 48 | 44 | 2 (accepted limitations) | 0 | 0 | 2 | not a clean pass |
| `qualification` | **PASS** | 170 | 59 | 4 (recorded in the inventory) | 0 | 0 | 107 | none |

- **`planar-release`.** The two FAIL rows are the accepted limitations `hlld2.PMHD01.deep.local` and `hlld2.PMHD02.deep.local`. The receipt lists them by name. Every other voting row passes.
- **`qualification`.** Its four FAIL rows are required by the inventory: `historical.PMHD01/02.deep.local` (the historical failures stand) and `hlld2+shock-layer.PMHD01/02.bounded.convergence` (the experimental method's recorded failures).
- **CTest.** `general` 14 of 14 tests, `bounded` 12 of 12, `planar-release` 11 of 11, `qualification` 13 of 13. No test is reported as failed, because the two tests that write recorded FAIL rows are told to expect exactly those rows (`--expected-fail`). The FAIL rows themselves are in the receipts.

## §10 frozen planar benchmark (default scheme `hlld2`)

The thresholds are unchanged. The local gate is strictly below 0.015 on the finest deep grid (6,400 cells, Δx = 0.3125 Mm). Errors are scaled conserved components in §10 units. For the two step-started shocks that gate is no longer mandatory (DECISIONS item 19): the rows are scored as before and stay FAIL.

| Case | Mesh | L1 (finest) | Ratios | Midpoint (worst) | Conservation | Boundary | Local max (finest) | Status |
|---|---|---:|---|---:|---:|---:|---:|---|
| PMHD01 oblique fast shock | bounded 400/800/1600 | 0.00817 | 0.642, 0.445 | 0.32 cells | 6.8e-17 | 1.5e-15 | — | PASS |
| | deep 1600/3200/6400 | 0.00179 | 0.494, 0.443 | 0.32 cells | 1.0e-16 | 3.6e-15 | **0.0813674** at x = 973.281 Mm, momentum_x, signed −0.0814, downstream | **FAIL** (accepted limitation) |
| PMHD02 perpendicular fast shock | bounded | 0.00431 | 0.702, 0.410 | 0.34 cells | 6.5e-17 | 1.8e-15 | — | PASS |
| | deep | 0.000902 | 0.497, 0.421 | 0.34 cells | 8.7e-17 | 6.2e-15 | **0.0325637** at x = 983.281 Mm, momentum_x, signed −0.0326, downstream | **FAIL** (accepted limitation) |
| PMHD03 contact | bounded | 0.00257 | 0.531, 0.763 | 0.27 cells | 4.7e-16 | 8.5e-16 | — | PASS (contact pressure 1.6e-15 p*) |
| | deep | 0.00101 | 0.579, 0.676 | 0.54 cells | 3.1e-15 | 1.3e-15 | 3.1e-16 | PASS (contact pressure 2.1e-15 p*) |
| PMHD04 refusal | 16 cells | — | — | — | — | — | — | PASS (0 failed checks) |

- **Gates.** L1 < 0.025 with ratios < 0.95; midpoint ≤ 4 cells; conservation ≤ 3 × 10⁻¹²; boundary ≤ 3 × 10⁻⁹; contact pressure ≤ 5 × 10⁻¹³ p*.
- **PMHD04 refusal checks:**
  - a uniform state is preserved bitwise with zero ledger;
  - a rewind is refused;
  - zero density and zero energy are refused;
  - injected stage faults give exactly 9 rejections and `exhausted`, with the parent state bitwise unchanged.
- **Solver behaviour.** No HLLD→HLL fallback occurred in any §10 run.
- **Local error per level** (1600 / 3200 / 6400 cells):
  - PMHD01: 0.1237 / 0.1011 / 0.0814, observed order ≈ 0.3;
  - PMHD02: 0.0506 / 0.0407 / 0.0326.

### Historical first-order HLL replayed on the new library (`qualification`)

| Row | Measured | Archived E1 | Status |
|---|---:|---:|---|
| `historical.PMHD01.deep.local` | 0.0396834 (Δ = −2.9 × 10⁻¹¹) | 0.0396833978 | FAIL (required); reproduction PASS |
| `historical.PMHD02.deep.local` | 0.0165471 (Δ = +9.9 × 10⁻¹²) | 0.0165470622 | FAIL (required); reproduction PASS |
| `historical.PMHD03.deep.local` | 6.5 × 10⁻¹⁶ | — | PASS |
| All historical integral, position, conservation and boundary rows | — | — | PASS |

The bounded EVIDENCE lines reproduce the archived `bounded.log` in every printed digit, including the step counts 354 / 708 / 1414.

### Diagnosis (diagnostic only; carries no vote)

**Deep local maxima from the matrix** (output knots at 15, 45, 90, 135 and 180 s). Values are DIAGNOSTIC; the first number is at 6,400 cells.

| Scheme | PMHD01 6400 | PMHD01 offset 0.37 cell / mirrored | PMHD02 6400 | PMHD02 offset / mirrored |
|---|---:|---|---:|---|
| `hll1` (historical) | 0.0397 | 0.0397 / 0.0397 | 0.0165 | 0.0165 / 0.0165 |
| `hlld1` | 0.0454 | 0.0454 / 0.0454 | 0.0183 | 0.0183 / 0.0183 |
| `hll2` | 0.0778 | 0.0779 / 0.0778 | 0.0315 | 0.0315 / 0.0315 |
| `hlld2` (candidate) | 0.0814 | 0.0810 / 0.0814 | 0.0326 | 0.0325 / 0.0326 |

1. **Location.** Every failing peak is a density deficit on the downstream material trajectory x₀ + v₂ₓt. The predicted positions are 973.2 Mm (PMHD01) and 983.3 Mm (PMHD02); the measured ones are 973.3 and 983.3 Mm. The peak is not at the shock.
2. **Characteristic projection** (`analysis/characteristics.cpp`, `matrix.*.trajectory.tsv`).
   - PMHD01, from 45 s onward: ≥ 99.5% of the defect at the peak lies in the **entropy family**, for both `hlld2` and `hll1`. Every other family is ≤ 2 × 10⁻⁴ (`hlld2`) or ≤ 4 × 10⁻³ (`hll1`).
   - `hlld2` entropy amplitude: −0.0813 (45 s), −0.0666 (90 s), −0.0588 (135 s), −0.0536 (180 s).
   - PMHD02 has B_n = 0, where the Alfvén, slow and entropy speeds coincide; its basis is reported irregular. Its momentum error is exactly v₂ₓ Δρ (1.574 × 0.0207 = 0.0326), the same density defect.
3. **Interpretation.** Shock formation from the exact discontinuous initial data emits an entropy wave, which is advected at the flow speed. It decays only through numerical diffusion. Second-order reconstruction diffuses it about half as much as first order, so the peak stays about twice as large (`hll2`/`hlld2` vs `hll1`/`hlld1`). The integrated L1 error, by contrast, improves about fourfold. The sub-cell offset and the mirrored problem change the peak by < 0.6%, so the defect is not a grid-alignment or orientation artifact.
4. **Repair constraints** (§10). Any repair must be conservative and physically justified, and must carry its own negative test. It must not move the exclusion band, select a phase or smooth the exported state. After a repair, rerun the complete bounded and deep matrix and both piston histories. The repair attempt is reported in the next section; it did not produce a compliant repair, and the owner then restricted the qualified scope (DECISIONS item 19).

## §10 frozen planar benchmark with the opt-in correction (experimental method `hlld2+shock-layer`; no release vote)

The benchmark, the initial data and every gate are the same as above. The correction is described in MANUAL §4.3.6. Its parameters were frozen before the second formal run (DECISIONS item 18) and have not changed. Since DECISIONS item 19 these rows are in the `qualification` group, which records the two FAIL rows below as expected.

| Case | Mesh | L1 (finest) | Ratios | Midpoint (worst) | Conservation | Boundary | Local max (finest) | Status |
|---|---|---:|---|---:|---:|---:|---:|---|
| PMHD01 oblique fast shock | bounded 400/800/1600 | 0.00248 | **1.026**, 0.353 | 0.094 cells | 6.9e-17 | 1.1e-15 | — | **FAIL** |
| | deep 1600/3200/6400 | 0.000438 | 0.627, 0.282 | 0.094 cells | 6.2e-17 | 1.1e-15 | 0.000648 at x = 973.281 Mm, momentum_x, downstream | PASS |
| PMHD02 perpendicular fast shock | bounded | 0.00242 | **1.039**, 0.348 | 0.095 cells | 9.5e-17 | 1.5e-15 | — | **FAIL** |
| | deep | 0.000419 | 0.629, 0.276 | 0.096 cells | 4.3e-17 | 4.0e-15 | 0.000232 at x = 983.906 Mm, momentum_x, downstream | PASS |
| PMHD03 contact | bounded and deep | | | | | | | PASS; all 11 rows identical to the `hlld2` rows |
| PMHD04 refusal | 16 cells | — | — | — | — | — | — | PASS (0 failed checks) |

- **Why the two ratio rows fail.**
  - L1 at 400 / 800 / 1,600 cells is 0.00684 / 0.00702 / 0.00248 for PMHD01 and 0.00669 / 0.00695 / 0.00242 for PMHD02. The first ratio is above 1.
  - The corrected shock is three to four faces wide. Its L1 error at one time depends on where the shock sits inside a cell, and that position differs between meshes at 180 s.
  - The L1 error is still smaller than that of `hlld2` at every level (PMHD01: 0.0286 / 0.0184 / 0.0082).
- **Ten scoring times (DIAGNOSTIC, not a row; REPAIR_INVESTIGATION.md §4.E).** The frozen ratio gate is met at five of ten times between 150 and 180 s and missed at five, for both cases. §10 forbids selecting a phase, so the two rows stand as FAIL.
- **Local error per level** (1600 / 3200 / 6400 cells):
  - PMHD01: 0.00089 / 0.00076 / 0.00065;
  - PMHD02: 0.00030 / 0.00027 / 0.00023.
- **Matrix rows** (`matrix.hlld2+shock-layer.*`, DIAGNOSTIC, 6,400 cells; plain / offset by 0.37 cell / mirrored):
  - PMHD01: 0.00064 / 0.00060 / 0.00065;
  - PMHD02: 0.00023 / 0.00023 / 0.00023;
  - PMHD03: 3.1 × 10⁻¹⁶ in all three.
- **Pistons with the correction** (rows `hlld2+shock-layer.piston_*`; all voting rows PASS). The ramp rows use the Lagrangian reference of the release group of the same build.
  - Smooth piston: all seven rows are identical to the `hlld2` rows. The correction never engages, because the shock forms inside a smooth compression and is never compact.
  - Sudden piston: speed error 7.5796052 × 10⁻⁵ (base 7.5796063 × 10⁻⁵), work error 4.83748 × 10⁻⁵ (base 4.83747 × 10⁻⁵), wall-heating diagnostic 0.095503 (base 0.095502). The correction declines every layer next to the wall.
- **Rows identical to `hlld2`:** 21 of 47 (the contact, the refusal, the smooth piston and the two sudden-piston boundary rows).
- **Scope of the correction** (MANUAL §4.3.6):
  - fast shocks only;
  - only shocks that are compact from the start, such as a step in the initial data; it does not act on a shock formed from smooth flow or born at a wall;
  - tested on isolated plane shocks only.

## §9.2 sudden piston (candidate `hlld2`, finest grid 6,400 cells)

| Row | B_n = 0 | B_n = 0.1 B* | Gate | Status |
|---|---:|---:|---|---|
| Shock speed, relative error | 7.58 × 10⁻⁵ | 7.58 × 10⁻⁵ | ≤ 1% | PASS |
| Wall work, relative error | 4.84 × 10⁻⁵ | 4.84 × 10⁻⁵ | ≤ 1% | PASS |
| Conservation (every level) | 1.3 × 10⁻¹⁶ | 7.0 × 10⁻¹⁷ | ≤ 3 × 10⁻¹² | PASS |
| Far boundary, exact sweep; transverse field stays exactly 0 | 0 | 1.4 × 10⁻¹⁶ | ≤ 3 × 10⁻⁹ | PASS |
| Wall-heating diagnostic, wall cell Δ(ρv_x) | 0.0955 | 0.0955 | 0.015 (no vote) | DIAGNOSTIC (exceeds): wall-cell density −3.2%, pressure +5 × 10⁻⁶, entropy proxy +0.054 |

The wall-heating DIAGNOSTIC rows of the matrix are 0.0119 (`hll1`), 0.0237 (`hll2`), 0.310 (`hlld1`) and 0.0955 (`hlld2`). HLLD resolves the wall-cell entropy layer with less diffusion. In every one of those schemes the sudden-piston speed and work errors are ≤ 3.2 × 10⁻⁴.

The speed and work rows of `hlld2+shock-layer` agree with these to five digits, and its wall-heating diagnostic is 0.0955 too; see the section on that candidate.

## §9.3 smoothly driven piston (candidate `hlld2`)

**Reference qualification.** The independent Lagrangian gas code is in `reference/`.

- **Analytic sudden-start verification (§9.3 item 1)** at 25,600 intervals: 16/16 checks PASS.
  - Front speed error 2.3 × 10⁻⁵ and wall work error 9.2 × 10⁻⁶ (limits 0.1%).
  - Budgets ≤ 1.1 × 10⁻¹⁶.
- **Reference ladder (§9.3 item 2):** 25,600, 51,200 and 102,400 intervals, plus 102,400 at Δt/2.
  - Speed uncertainty 1.5 × 10⁻⁶ and work uncertainty 2.7 × 10⁻⁶ (limit 0.1%). Successive changes decrease.
  - Front uncertainty 2.67 km.
  - Local reference uncertainty on the scored cells, at most 7.6 × 10⁻⁴ (limit 0.0015). Successive changes decrease.

| Row | B_n = 0 | B_n = 0.1 B* | Gate | Status |
|---|---:|---:|---|---|
| `hlld2.piston_ramp.reference` | 2.65 × 10⁻⁶ | (shared) | ≤ 0.1% | PASS |
| Speed 135–180 s, relative + uncertainty | 7.96 × 10⁻⁵ | 7.96 × 10⁻⁵ | ≤ 1% | PASS |
| Work 0–180 s, relative + uncertainty | 5.27 × 10⁻⁵ | 5.28 × 10⁻⁵ | ≤ 1% | PASS |
| Local max + uncertainty, 6,400 cells | **0.00808** (wall side, x = 246.7 Mm, momentum_x) | 0.00808 | < 0.015 | PASS |

- **Local error per level** (1600 / 3200 / 6400 cells): 0.0211 / 0.0130 / 0.0081. The upstream side is 1 × 10⁻¹⁵.
- **Scored support at 6,400 cells:** 97 wall-side cells and 5,279 upstream cells; at 1,600 cells there are 24 wall-side cells. This matches the support of about 97 / 24 cells predicted in decision row 06.
- **With the correction:** the rows of `hlld2+shock-layer` are identical to these.

## §7 planar degeneracy exercise and unit tests

| Test | Result |
|---|---|
| `face_kernel` (HLL, HLLD; 9 check families incl. fan-state Rankine–Hugoniot, moving wall, refusals) | PASS = 198, FAIL = 0, DIAG = 22 |
| `degeneracy` (§7, 724 cases, independent SI reference for branches and speeds) | PASS = 724, FAIL = 0, SKIP = 2 (meridional pole/equator replay and §11 CT bound: part 2); 0 HLLD→HLL fallbacks; degenerate limit used in 60 cases |
| `config` (strict parser, SHA-256) | PASS = 209, FAIL = 0 |
| Reference unit tests | planar_jump 85/85, leading_front 33/33, gas_riemann 34/34 |
| `column.*` (12 rows: GCL, Galilean, mirror, stationary contact, closure, wall mass and work, exact landing, ramp position, halving, refusals, characteristic projection) | all PASS |
| `solver_registry` (registry and front end with negative controls; an external Rusanov solver against an independent SI formula; the generic contract on every registered solver) | PASS = 32, FAIL = 0 |
| `correction.*` (18 rows, `tests/test_flux_correction.cpp`) | all PASS; details below |

**Rows of the flux correction** (tolerances in brackets).

| Row | Result |
|---|---|
| `registry` | 25 expectations, including the frozen parameter values and five refused parameter sets |
| `relative_flux_identity`, `fast_eigenvector`, `frame_map` | 7.1 × 10⁻¹⁵, 1.2 × 10⁻⁹, 8.5 × 10⁻¹⁵ against independent formulas |
| `projected_layer_on_line` | corrected fluxes on the jump-condition line to 4.1 × 10⁻¹⁵ (0.66 before the correction) |
| `refuses_non_shock_layers` | nine negative cases left bitwise unchanged |
| `weight_continuity` | two scans of 2,001 samples: the largest increment is 0.42% of the full change (5%); both ends exactly 0 |
| `end_faces_untouched` | a correction that changes an end face is refused by the column |
| `inactive_uniform`, `inactive_contact`, `inactive_smooth_compression`, `inactive_formed_shock` | bitwise identical to the uncorrected run in all four |
| `galilean_column`, `mirror_symmetry` | 9.1 × 10⁻¹⁵ and 1.4 × 10⁻¹⁴ with the correction active (1 × 10⁻¹¹) |
| `conservation_closure`, `wall_mass_and_work` | 7.8 × 10⁻¹⁷; wall mass receipt exactly 0, with 52 layers declined at the wall |
| `startup_emission_control`, `startup_emission` | negative control: 0.124 without the correction, 0.00089 with it (PMHD01, 1,600 cells) |

**Kernel changes made during this work** (DECISIONS items 12–13). The independent tests found three kernel defects and one test-design error; each was fixed and re-verified.

- non-finite μ₀ was accepted;
- the HLLD tangential star state was inconsistent near D → 0, which caused 12 fan-residual FAILs;
- a receding wall returned a negative wall pressure;
- the 25% HLL wall-pressure gate cannot be met by any correct HLL. The row is now DIAGNOSTIC, pending owner confirmation.

## Applications and build configurations

| Check | Result |
|---|---|
| `amhd-run` on `planar-brio-wu.in` / `planar-piston-ramp.in` / `planar-fast-shock.in` | exit 0 / exit 0 / exit 0 |
| `planar-fast-shock.in` with `flux_correction=shock-layer` / `none` | 704 layers corrected / 0 (manifest) |
| `amhd-run` on a stage B problem (`solar-cap-1`) | exit 2, refused (expected); the message lists the seven enabled problems |
| Outputs of the four planar runs against the fourth formal job | every file except `manifest.txt` is byte-identical (5, 7, 5 and 5 files); the manifests have schema `amhd-run-manifest-3`, and the ramped piston reads `unclassified` with the second label (DECISIONS item 29) |
| Same-binary repeat of the deep rows | 16/16 rows identical for `hlld2` (against `planar-release`) and 16/16 for `hlld2+shock-layer` (against `qualification`): status, measured value, location |
| No-sun build (`AMHD_SOLAR=OFF`): `general`, `planar-release` | `general` RECEIPT PASS (38/38). `planar-release` RECEIPT PASS WITH 2 ACCEPTED LIMITATIONS, the same two rows. All 38 and all 48 rows are identical to the main build's (`cross-build-comparison.txt`). |
| Sanitizer build (ASan + UBSan, Debug; the reference instrumented too): `general`, `bounded` | RECEIPT PASS (38/38) and RECEIPT PASS (65/65); no sanitizer report; all rows identical to the main build's |
| `AMHD_MPI=ON` | refused at configure time (exit 1, decision row 14 message; `mpi-refusal.log`) |
| Placeholder tokens; trailing whitespace; proposal digest | 191 files clean (`general.no_amps_placeholders` PASS in all three builds); no trailing whitespace; `f61e8633…b19b88b` unchanged |

## Changes since the first formal run (18 December 2026; all covered by the current formal job)

**Extensible face solvers** (owner instruction; DECISIONS item 16; MANUAL §4.3.5).
- The Riemann solver is no longer hard-wired. Solvers are `FaceSolver` objects in a name registry; HLL and HLLD were moved verbatim into `src/solvers/`. The column, `amhd-run` (`solver=`) and the test schemes (`<solver><order>`) accept any registered solver.
- New test `solver_registry` (rows in `general` and `bounded`).

**Opt-in stage-flux corrections** (owner decision; DECISIONS items 17 and 18; MANUAL §4.3.6).
- A correction is a `FluxCorrection` object in a name registry. The default name `none` leaves the scheme unchanged bit for bit. The column, `amhd-run` (`flux_correction=`) and the test schemes (`<solver><order>+<correction>`) accept any registered correction.
- The built-in correction `shock-layer` puts the fluxes inside a captured fast shock on the jump-condition line. Its source is `src/corrections/shock_layer.cpp`.
- New test `flux_correction` (18 rows `correction.*` in `general` and `bounded`), 47 release rows `hlld2+shock-layer.*`, 15 matrix rows, and the example deck `planar-fast-shock.in`.

**Owner decision on the qualified scope** (DECISIONS item 19; MANUAL §1.3 and §7.3).
- `amhd-receipt` has a new inventory class, `LIMITATION`: the row must exist with status FAIL, is listed in the receipt, and makes it read "PASS WITH n ACCEPTED LIMITATION(S)". The receipt self-test has seven new cases.
- The two step-start local rows of `hlld2` are `LIMITATION` entries. The four tests and 47 rows of `hlld2+shock-layer` moved from `planar-release` to `qualification`.
- `amhd-planar-benchmark --expected-fail` makes a test exit 0 only when exactly the named rows fail.
- No solver, correction, gate or scored value changed.

**Rows unchanged across the six formal part-1 jobs** (status, `repr(measured)` and location).
- All 219 rows of the first job are identical in the second.
- All 319 rows of the second job are identical in the third: 272 in the same group, and the 47 rows of `hlld2+shock-layer` after their move to `qualification`. The third job has no other row.
- All 319 rows of the third job are identical in the fourth, each in the same group. The fourth job has two other rows: `uct` in `general` and in `bounded`.
- All 321 rows of the fourth job are identical in the fifth, each in the same group. The fifth job has no other row.
- All 321 rows of the fifth job are identical in the sixth (`amhd-review.ENNQAC3i`, on the source with stage B), each in the same group, as are the 86 rows of the build without the solar packs and the 103 of the sanitizer build. The sixth job has no other row (`test_output/axisymmetric_mhd/amhd-stage-b.npw2OynC-analysis/compare_part1.out`).
- All 510 rows of the sixth job are identical in the seventh (`amhd-review.HccLFakK`, on the source with the shock-front switch): 321 of the main build, 86 of the build without the solar packs and 103 of the sanitizer build, each in the same group, and the seventh job has no other row. Compared: status, measured value, unit, gate, comparison, location, oracle, reason, artifacts and all 6,171 additional records that are not clock readings. The fields left out are the clock, the token of the run, the path and hash of the executable, and the digests of the four Lagrangian reference files in 15 rows; those files differ between the jobs only in two header lines, the command line and the wall time, and in no data line (`test_output/axisymmetric_mhd/part2-stage-b-switch/compare_part1_seventh.out`).
- All 510 rows of the seventh job are identical in the eighth (`amhd-review.w3VQrGmb`, on the code digest of the formal stage B run of record), by the same comparison: the same fields, the same 6,171 additional records, and the same fields left out. The four Lagrangian reference files differ again only in the command line and the wall time, and the outputs of the four planar runs of `amhd-run` only in the path and hash of the executable in the manifest (`test_output/axisymmetric_mhd/part2-stage-b-switch/compare_part1_eighth.out`).
- All 510 rows of the eighth job are identical in the ninth (`amhd-review.UyV8T8Ux`, on the code digest of the third formal stage B run), by the same comparison. The Lagrangian reference files differ only in the command line and the wall time, and the outputs of the four planar runs of `amhd-run` only in the path and hash of the executable in the manifest (`test_output/axisymmetric_mhd/amhd-stage-b.kVHLOclh-analysis/compare_part1_ninth.out`).

**Earlier evidence kept reproducible.** The exact source of each formal job is archived under `test_output/axisymmetric_mhd/source-snapshots/` and matches that job's per-file SHA-256 list:
- `library-8c3dfb30-formal-amhd-review.1Y49iRIw.tar.gz` (SHA-256 `71a67ac5…85f6`);
- `library-3b5fae0b-formal-amhd-review.YrvHQs0S.tar.gz` (SHA-256 `e27d9133…dd99`);
- `library-0557904b-formal-amhd-review.wem0CIe6.tar.gz` (SHA-256 `cf234e3c…a158`);
- `library-d3aaebe9-formal-amhd-review.Q7wTbphR-and-amhd-stage-a.pc6z8c7c.tar.gz` (SHA-256 `2ad85ec5…c7af`): one source, two formal jobs.
- `library-1df18794-formal-amhd-review.kAueQdZq-and-amhd-stage-a.3M5o3TCj.tar.gz` (SHA-256 `434c7434…555b`): the present source; one source, two formal jobs.

## §10 repair work and its outcome (no compliant repair; scope restricted by the owner)

Requested by the owner on 18 December 2026, before part 2, and limited to diagnosis, repair and retesting (§10 disposition item 2). No gate, exclusion band, initial condition or benchmark was changed. The full record is **REPAIR_INVESTIGATION.md**; development outputs are in `test_output/axisymmetric_mhd/repair-investigation-20261218/`.

- **Cause.** The flux of the mixed states inside a captured shock does not satisfy the jump conditions. The start-up from a step leaves the excess behind as an entropy wave. The emitted content is proportional to Δx and is the same for HLL, HLLD and Rusanov.
- **What does not work:** other solvers, more diffusion, other Courant numbers, a sharpening reconstruction, and Noh's artificial heat flux (at most 15%).
- **What removes it.** The `shock-layer` correction forces the fluxes of a five-face shock stencil onto the jump-condition line, with a continuous weight. PMHD01 deep local goes from 0.0814 to 0.00065 and PMHD02 from 0.0326 to 0.00023.
- **Scope set during development.** Three layer rules were built, and all three repair the frozen shock rows. The first passed the smooth piston only in a narrow island of its parameters. The second failed it (0.025). The adopted rule acts only on shocks that are compact from the start, so on both pistons it leaves the base scheme in charge.
- **Sensitivity.** Of eighteen one-at-a-time parameter changes, seventeen leave the repaired rows below 0.0012 and the smooth piston at 0.0080 to 0.0081. The exception is a three-face stencil, which is too narrow (PMHD01 deep local 0.092). The parameters were chosen with the frozen rows in view; there is no separate hold-out problem.
- **Stop conditions of DECISIONS item 17.** Three are met: Galilean and mirror symmetry with the correction active, bitwise inactivity, and parameters frozen before the formal run. The fourth is **not met**: the frozen convergence-ratio rows do not pass at every sub-cell position of the shock.
- **Disposition after the second formal run.** No candidate passed every mandatory row, so the open defect went to review (§10 item 4, DECISIONS item 17).
- **Outcome (DECISIONS item 19).** The owner accepted six recommendations written by the implementer:
  - the four FAIL rows stand and no gate changes retroactively;
  - the qualified scope is smoothly driven shocks and contacts, and `hlld2` goes forward with its two step-start rows as accepted limitations;
  - the correction stays experimental;
  - the convergence-ratio gate is unchanged;
  - no wider corrected shock and no further tuning.
- **Why the scope restriction was judged acceptable:** every scheme of the matrix fails the step-start gate (0.040 to 0.081 for PMHD01); the peak falls as Δx^0.3, so refinement cannot reach it; the part-2 driver is a sin² pulse and the ring starts from a Gaussian; the smooth piston passes at 0.0081.
- **What it costs.** Two rows left the mandatory set after they failed. Step-started shocks, and any remap of a captured shock, are outside the qualified scope.

## Provenance

- **Formal job:** `test_output/axisymmetric_mhd/amhd-review.kAueQdZq/` (20 December 2026, 11:12 to 12:36 CST). It contains `review.log`, `source-files.sha256`, the build logs, the CTest logs per group, `<build>/results/<group>/current/{rows,artifacts,receipt.txt}` for the three builds, the reference ladder in `build/results/lagrangian-reference/`, the `amhd-run` outputs, `cross-build-comparison.txt`, `mpi-refusal.log` and `unit-logs/`. The last three were added after the script ended, by running the job's own programs; no row was written by them.
- **Identity:**
  - revision `1dfd438956573b8a6c1a6e4e0f576d3069299258`; the library is untracked;
  - library code digest `1df1879495157cc0fac3bea3ad5dc1ba0c474d21f5324c1625a9a1fb1c42e278`, the SHA-256 of `source-files.sha256`, which lists the 167 non-Markdown files of `src/axisymmetric_mhd`; the formal stage A job `amhd-stage-a.3M5o3TCj` has the same digest. Eight files differ from the source of the previous two formal jobs (`part2-stage-a/development-20261220/source-changes-item29.txt`); none was added or removed;
  - g++ 9.4.0, CMake 3.16.3;
  - flags `-O3 -Wall -Wextra -Werror -pedantic -fno-fast-math -ffp-contract=off`;
  - serial, no MPI or OpenMP, deterministic (no random state).
- **Command:** `AMHD_JOBS=1 taskset -c 29 sh src/axisymmetric_mhd/tests/run_review.sh`, from the AMPS root.
- **Sixth formal part-1 job, on the present source:** `test_output/axisymmetric_mhd/amhd-review.ENNQAC3i/` (21 December 2026, 23:24 CST, to 22 December, 00:06 CST), command `AMHD_JOBS=4 taskset -c 18,25,26,27,28,29,34 sh src/axisymmetric_mhd/tests/run_review.sh` from the AMPS root. Same revision, compiler and flags; library code digest `9b26cb66b99010e2f81d44f88c04e5e89a059c35aec340683cfa11afa20453e7` (270 non-Markdown files), the digest of the formal stage B job. Its rows are identical to those of the fifth job.
- **Seventh formal part-1 job, on the source with the shock-front switch** (the present library files; the test program of the rows `switch.*` changed afterwards, DECISIONS item 36)**:** `test_output/axisymmetric_mhd/amhd-review.HccLFakK/` (22 December 2026, 06:47 to 07:35 CST), command `AMHD_JOBS=4 taskset -c 25,26,27,29,34 sh src/axisymmetric_mhd/tests/run_review.sh` from the AMPS root. Same revision, compiler and flags; three builds with no compiler warning; library code digest `22181c7b31a6c876fdebd68d7b91b483176f8b81873e220c07821390c4bb0f7d` (271 non-Markdown files), the digest of the stage B job `amhd-stage-b.fS1AVfi6`, which was stopped. Its rows are identical to those of the sixth job.
- **Eighth formal part-1 job, on the code digest of the stage B run of record:** `test_output/axisymmetric_mhd/amhd-review.w3VQrGmb/` (22 December 2026, 19:52 to 20:37 CST), the same command. Same revision, compiler and flags; library code digest `10bf4cca04c26a66194d4e36ab011ec783f010a7e7d57dfdcb3a79238b1e58a0` (271 non-Markdown files). Against the seventh job one file differs, `tests/test_solar_switch.cpp` (DECISIONS item 36). Its rows are identical to those of the seventh job.
- **Ninth formal part-1 job, on the code digest of the third formal stage B job:** `test_output/axisymmetric_mhd/amhd-review.UyV8T8Ux/` (23 December 2026, 17:15 to 18:06 CST), the same command (`AMHD_JOBS=4 taskset -c 25,26,27,29,34 sh src/axisymmetric_mhd/tests/run_review.sh`). Same revision, compiler and flags; library code digest `9bac9141426a8dbf45e169444c2e531ff64357d72bd9116a1d854a9e7b88ea6f` (271 non-Markdown files, the list of the third formal stage B job). Against the eighth job six files differ, those of DECISIONS item 38. Its rows are identical to those of the eighth job.
- **Formal stage B job:** `test_output/axisymmetric_mhd/amhd-stage-b.npw2OynC/` (21 December 2026, 13:16 to 23:16 CST), command `AMHD_JOBS=4 AMHD_CAMPAIGN_CORES=18,25,26,27,28,29,34 taskset -c 18,25,26,27,28,29,34 sh src/axisymmetric_mhd/tests/run_stage_b.sh` from the AMPS root; same digest. Its results are under [First formal stage B run](#first-formal-stage-b-run-21-december-2026).
- **Second formal stage B job, the run of record:** `test_output/axisymmetric_mhd/amhd-stage-b.usqtPnL3/` (22 December 2026, 10:53 to 19:52 CST), the same command; library code digest `10bf4cca04c26a66194d4e36ab011ec783f010a7e7d57dfdcb3a79238b1e58a0` (271 non-Markdown files), the digest of the eighth part-1 job. Its results are under [Second formal stage B run](#second-formal-stage-b-run-22-december-2026-with-the-shock-front-switch). The read-only analysis of its archives is in `test_output/axisymmetric_mhd/amhd-stage-b.usqtPnL3-analysis/` (`c1` to `c5`, run as `/usr/bin/python3 -I -B cN.py`; `README.txt`); it gives no row of record. The job `test_output/axisymmetric_mhd/amhd-stage-b.fS1AVfi6/` was started on the digest of the seventh part-1 job and stopped before its campaign (`STOPPED.txt`); none of its rows is used.
- **Third formal stage B job, with the finer comparison of DECISIONS item 38; the current run of record of stage B:** `test_output/axisymmetric_mhd/amhd-stage-b.kVHLOclh/` (22 December 2026, 21:26 CST, to 23 December 2026, 17:15 CST; script exit status 0; 129 PASS, 5 FAIL of 134 rows of `solar`; campaign of 150,136,567,387 bytes), the same command; row comparisons, a read-only analysis and the flank study of DECISIONS item 39 in `test_output/axisymmetric_mhd/amhd-stage-b.kVHLOclh-analysis/` (`README.txt`); library code digest `9bac9141426a8dbf45e169444c2e531ff64357d72bd9116a1d854a9e7b88ea6f` (271 non-Markdown files; six differ from the second job: the inventory, the run matrix, the scorer, and texts in the pilot, in `cmake/AmhdTests.cmake` and in `tests/run_stage_b.sh`). Development output that preceded it, none of it of record: `test_output/axisymmetric_mhd/amhd-dev-finer-rehearsal.BbGyNisN/`, `amhd-dev-finer.vTyQE2Ly/` and `amhd-dev-finer-smoke.VBkhAurD/`, each with a `README.txt`.
- **Development directory of DECISIONS item 40; not a formal job:** `test_output/axisymmetric_mhd/amhd-dev-r2.yJGHcozt/` (24 and 25 December 2026). It holds the build, the eight known-answer rows of the second reading in both runs (`partc/`, the rerun of item 41 in `partc/run2/`), the read-only diagnosis of the two rows that failed first and the read-only measurement of layer widths behind reading af (`diag/`), the two development rehearsals of the changed scorer (`rehearsal-record/`, `rehearsal-dev/`), part D (`partd/`: the construction output, the run of 25 December 2026 in `run2/` with its two sealed archives of 6.0 G, and the read-only diagnosis of its result in `diag/`, with the read-only programs behind item 44), the arithmetic of item 44 (`wall-design/`), the work on the test of item 44 (`wall/`: the construction output, the wiring run on 128×32 and the two development runs in `run1/`) and a `README.txt` with the commands. The source it was built from is the present tree; that tree has no formal run.
- **Design analysis for the shock-front switch (22 December 2026; read-only, no row of record):** `test_output/axisymmetric_mhd/amhd-stage-b.npw2OynC-analysis/cure-design/` (`b1` to `b6`, run as `/usr/bin/python3 -I -B bN.py`), and the black-box Athena++ run `/data/vtenishe/codes/verification/athena/quirk-20261222/` (`run_quirk.sh`; Athena++ commit `5756e631`, three flux functions, with and without a field along the shock normal).
- **Formal stage A job:** `test_output/axisymmetric_mhd/amhd-stage-a.3M5o3TCj/` (20 December 2026, 11:12 to 12:59 CST), command `taskset -c 30,31 sh src/axisymmetric_mhd/tests/run_stage_a.sh` from the AMPS root. Same revision, compiler, flags and library code digest as the part-1 job; its results are under [Second formal stage A run](#second-formal-stage-a-run-20-december-2026-after-decisions-item-29).
- **Earlier formal jobs, kept and not overwritten:**
  - `amhd-review.1Y49iRIw` (library digest `8c3dfb30…f8e1`): the first run, `hlld2` only;
  - `amhd-review.YrvHQs0S` (library digest `3b5fae0b…73d1`): both methods under the original mandatory set; its `planar-release` receipt FAILED on four rows;
  - `amhd-review.wem0CIe6` (library digest `0557904b…4a07`): the first run under DECISIONS item 19, before stage A; 319 rows, all reproduced by the fourth job;
  - `amhd-review.Q7wTbphR` (library digest `d3aaebe9…9f9b`): the first part-1 run on the source that contains stage A; 321 rows, all reproduced by the current job;
  - `amhd-stage-a.pc6z8c7c` (the same digest): the first formal stage A run; its receipt is FAIL on the six rows that DECISIONS item 29 then accepted as limitations.
- **Superseded job:** `test_output/axisymmetric_mhd/amhd-review.5bNKj3fJ/` is kept as evidence; see its `STOPPED.txt`. Its planar-release group hit an infrastructure ERROR: the wrapped verification was registered as the bare name `sh`, so execv returned exit 127. The job was stopped before its later stages.
- **Historical archive:** `test_output/srcSEP/planar-baseline.rgmo9UGK/`.

## Open items

1. **Stage B: the formal run with the finer comparison is made; five rows fail, and the owner decides how they are recorded** (DECISIONS items 37 and 38; see [Second formal stage B run](#second-formal-stage-b-run-22-december-2026-with-the-shock-front-switch)). The run of record is `amhd-stage-b.usqtPnL3` (22 December 2026; 120 PASS, 3 FAIL of 123). The switch of DECISIONS item 35 removed the instability of the front, and all 17 of its rows pass (two unit rows by the fixture that the owner amended in DECISIONS item 36). The three rows that failed in the first formal run (job `amhd-stage-b.npw2OynC`, 21 December 2026; 103 PASS, 3 FAIL of 106; see [First formal stage B run](#first-formal-stage-b-run-21-december-2026)) fail again, on the flank of the front, as item 35 expected. DECISIONS item 34 left two questions for this rerun, and the owner answered them in item 37: the base comparison must contain samples inside the cap, by a finer pair of meshes, and the three rows stay FAIL and open until that comparison is in. Item 38 is the design of that comparison (2,048×512 against 1,024×256; eleven rows), which the owner approved on 22 December 2026. Its order of work: the inventory first, then the code, a development pass with a smoke run, and the formal reruns. The formal stage B run is made (job `amhd-stage-b.kVHLOclh`, 22 to 23 December 2026; 129 PASS, 5 FAIL of 134; see [Third formal stage B run](#third-formal-stage-b-run-22-to-23-december-2026-with-the-finer-comparison)). Inside the core of the drive 1,024×256 and 2,048×512 agree within every gate. `cap.finer.compression` (3.03% against 2%) and `cap.finer.normal_speed` (5.58% against 2%) fail at 45°, on the flank, where the compression converges more slowly than first order. The owner decided on 23 December 2026 that the five rows stay FAIL for now and that a read-only study of the flank comes first (DECISIONS item 39). The study is made (see [Flank study](#flank-study-decisions-item-39-23-december-2026)): the jump that the front's own motion implies agrees between the two finest meshes to 0.4% at 45°, and what differs is the solution within about 15 cells behind the captured front, where the tracker reads. On 24 December 2026 the owner asked for a design of the tracker's reading and approved it as DECISIONS item 40 (see [Second reading of the front](#second-reading-of-the-front-decisions-item-40-24-december-2026)). Its known-answer check on the manufactured field gave 6 PASS and 2 FAIL of 8 rows in a development build. The owner then decided that the second reading takes the tracker's far upstream fit (DECISIONS item 41), and the check run again gives 8 PASS of 8. The eleven campaign rows are in the scorer and have no result yet. Part D of item 40, the plane shock run by the solver, was run on 25 December 2026 by the owner's decision of item 42 and gave 6 FAIL of 6 rows: the shock formed from the jump of that test is stronger than the exact one. The work stopped there. The owner decided on 25 December 2026 that the test is replaced, on paper first (DECISIONS item 43); the owner approved the design of the replacement on 25 December 2026 (DECISIONS item 44), and its development runs on 512×128 and 1,024×256 gave 6 FAIL of 6 rows: the tracker refused every scored sample because of a ripple behind the front, which is as strong on the finer mesh. The work stopped there. **Open for the owner:** what is done with the test of item 44; how the five rows are recorded; whether the flank is declared an unsupported interval; reading ag of item 31, which is for the owner's review.
   - *Stage A is decided* (DECISIONS item 29): the six rows stay FAIL as accepted limitations, and the current formal run reads PASS WITH 6 ACCEPTED LIMITATIONS (job `amhd-stage-a.3M5o3TCj`).
   - *Still open inside item 29, for the owner's review:* the value `unclassified`, the wording of the second label, the rule name and the schema token; the ramp threshold itself; and whether the label of stage A stays EXPERIMENTAL.
2. **Owner review of the implementation choices:** DECISIONS items 1–11, 14–16 and 18. Items 12 and 13 were confirmed (item 17); the implementation of item 19 was approved before it was made.
3. **Commit.** Nothing is committed. The owner commits (DECISIONS item 17).
4. **Local error at part-2 resolution: measured** (diagnostic; see [the resolution study](#resolution-study-term-3--diagnostic-no-vote)). For stage B the owner will have to decide how the cap gates treat the layer next to the driver, which the study indicates is not converged on any §16 grid, and whether the 256×64 grid is a useful refinement level. Both are put to the owner as choices a and b of DECISIONS item 30.
5. **Before the correction is reconsidered** (DECISIONS item 19): tests it was not tuned on, with its parameters frozen.
6. **Stage A work still owed:** the series archive written from the solver. The archive schema requires per-cell records that the stage A solver does not produce; DECISIONS item 30 places it in stage B (choice f, approved on 20 December 2026); it is not written yet. The §6 magnetic-energy record does not apply (DECISIONS item 29). The two-dimensional path of `amhd-run` and the manifest entry of term 5 exist; nine of its choices await the owner (DECISIONS item 28), as do the fifteen of item 22. The 200-step timing pilot of term 7 belongs to stage B (it precedes the cap campaign).
7. **Fresh formal part-1 run: made** (`amhd-review.kAueQdZq`, 20 December 2026, on the source after DECISIONS item 29; it reproduced every row of the fourth job), **and made again on the stage B source** (`amhd-review.ENNQAC3i`, 21 to 22 December 2026; it reproduced every row of the fifth), **and again on the source with the shock-front switch** (`amhd-review.HccLFakK`, 22 December 2026; it reproduced every row of the sixth), **and again on the code digest of the stage B run of record** (`amhd-review.w3VQrGmb`, 22 December 2026, after DECISIONS item 36 changed one test program of the group `solar`; it reproduced every row of the seventh), **and again on the source with the finer comparison of DECISIONS item 38** (`amhd-review.UyV8T8Ux`, 23 December 2026; it reproduced every row of the eighth).
8. **Reference package, not run:** the sudden start at 51,200 and 102,400 intervals (label `reference-ladder`). It is not required by §9.3 item 1, which the 25,600 verification satisfies.
9. **Observation:** in the face-kernel random-state sweep, 22.5% of the random pairs (225/1000) fall back from HLLD to HLL with `nonpositive_star`. No fallback occurred in any planar benchmark, piston or degeneracy case. The fallback is flagged and counted, never silent.
10. **Design A, for external review** (DECISIONS item 23): draft 5.0, `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v5.md`, answers the fourth technical review (`DESIGN_A_CORONAL_SHOCK_REVIEW_v4.md`; response in `DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v4.md`). The earlier reviews and responses are kept, and drafts 1.0 to 4.0 are unchanged. Proposed, not approved, nothing implemented; questions DA-01 to DA-13 await the owner. The fourth review retains the architecture and the phase order, and asks for the stage B energy and audit definitions to be settled before DP1a is frozen and the base law before DP3. Draft 5.0 keeps the proposal to move a minimal quiet-state interface (N11) into stage B work before stage B first uses subtraction; that needs the owner's decision (DA-10). Draft 5.0 also replaces the base's list of reservoir targets by one law, which makes the base absorb compressive waves; the reviewers and the owner are asked to judge that change (DA-02). It rests on linear analysis and examples, not on a solver run. **Update of 20 December 2026:** the owner accepted the recommendations DA-01 to DA-13 (DECISIONS item 24). Draft 5.1, `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v5_1.md`, records those decisions, adds a base at 1.012 R☉ to the base-height sensitivity test V14 (1.05 R☉ stays the default), and notes that the ledger denominator follows the corrected stage A convention (item 25). Draft 5.0 is unchanged. Evidence: `test_output/axisymmetric_mhd/design-a-base-height-20261220/` (script, output, `SHA256SUMS`). Nothing of design A is implemented, and none of it is authorized before stage B.
11. **Observation from the design A review (finding R2):** `subtract_equilibrium` stores the operator of the initial state, so a perturbation present in the initial data is held fixed (`src/meridian_solver.cpp`, `Init` and `Combine`; MANUAL §11.2 now carries a caution). The mode is outside the stage A gates (DECISIONS item 21), but stage B's two-run pulse test (v3 §8) needs a quiet state stored separately from the initial state. That interface change (design A N11) needs a decision before stage B uses subtraction. Second observation (design A review 2, finding 3): with subtraction, the tag flux is the upwind fraction times the face mass flux and `Combine` subtracts mass and tag rates cell by cell, so where the quiet state's discrete mass rate is not zero the fraction of a uniformly tagged parcel changes. Draft 3.0's N11 shares one effective face mass flux between continuity and tags and never subtracts tags. This matters for stage B only if its tagged cap runs use subtraction. Third observation (design A review 3, finding 1): the N11 face flux already contains the subtraction, so keeping `Combine`'s cellwise subtraction beside it would remove the quiet mass rate twice; draft 4.0 replaces the cellwise path instead of adding to it, and computes each quiet counterpart with the live face's stencil (HLL fallback, N4, N5). The stage A ledger books each accepted step's weighted net increment and sums the absolute values of those step increments for its scale (MANUAL §11.5). Fourth observation (design A review 4, findings 1 and 2): the stage A solver has no gravity and stores gas, kinetic and magnetic energy, with no potential term in `Recover`; a run with gravity is to store the v3 proposal's combined energy and add the potential once, through the face mass flux. The stage A boundary term is one net number per quantity and stage, so an entry-by-entry boundary audit needs taps that do not exist yet. The tag flux takes its donor from the sign of the numerical mass flux; under N11 the donor must follow the sign of the effective flux. All three belong to N11 (draft 5.0) and are outside the stage A gates. No code was changed.
