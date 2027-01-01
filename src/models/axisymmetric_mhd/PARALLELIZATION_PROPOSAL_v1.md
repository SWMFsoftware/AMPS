# Parallel operation of the axisymmetric MHD library: a design for MPI and a plan for OpenMP

**Proposal, decided by the owner on 28 December 2026 · Draft 1.6 · 31 December 2026**

**Status: the owner accepted the fourteen recommendations of Section 11 on 28 December 2026 and ordered step MP0 (DECISIONS item 65). Step MP0, the measurement of the serial solver, is done (Section 2.8; items 66 and 81). Step MP1, ordered by the owner on 28 December 2026, is done (Section 8; items 67 to 69 and 77): the source of the solver has the structure of Section 4.10 for one piece, and its results are those of the committed library. Step MP2a, ordered by the owner on 29 December 2026, is done (Section 8; items 71 and 72): the solver can cut its mesh into radial slabs that live in one process. Step MP2b, ordered by the owner on 30 December 2026, is done (Section 8; items 75 and 76): the mesh can be cut in angle as well, into any process grid. Step MP3, ordered by the owner on 30 December 2026, is done (Section 8; items 79 and 80): the pieces can live in several MPI processes. Such runs are development evidence. Step MP4, ordered by the owner on 30 December 2026, is done (Section 8; items 82 to 85 and 90): permanent tests compare the solver on several pieces and processes with the solver in one piece. No other step is started. This document changes no code, no gate, no row and no earlier document.**

- **Draft 1.1** records the decision, puts the measurement of step MP0 in the place of the estimates (Sections 2.8 and 6), and adds Section 12 on the goal the owner stated: the solver advanced inside the SEP simulation. Draft 1.0, as the owner read it, is kept beside the measurement's evidence.
- **Draft 1.2** records step MP1 in Sections 4.10 and 8, and nothing else. Draft 1.1 is kept beside the evidence of step MP1.
- **Draft 1.3** records step MP2a: "as built" notes at the end of Sections 4.2, 4.4, 4.6, 4.7, 4.9, 4.10 and 4.11, one row in Section 8 and one in Section 9. The design text itself is not rewritten; where the note differs from it, the note holds. Draft 1.2 is kept beside the evidence of step MP2a.
- **Draft 1.4** records step MP2b in the same way: notes in Sections 4.2, 4.4, 4.7 and 4.9, one row in Section 8 and one line in Section 10. It also records in Section 8 that the long tests of step MP1 are done. Draft 1.3 is kept beside the evidence of step MP2b.
- **Draft 1.5** records step MP3 in the same way: notes in Sections 4.2, 4.4, 4.6, 4.7, 4.9 to 4.13, one row in Section 8, one in Section 9 and lines in Sections 1, 6 and 10. Draft 1.4 is kept beside the evidence of step MP3.
- **Draft 1.6** records step MP4: the introduction and one row of Section 8, and one line of Section 5's test runner. Draft 1.5 is kept beside the evidence of step MP4.
- The library is serial by decision. Row 14 of the review table reads "Serial first. Parallel operation is decided after the §17 pilot", term 6 of DECISIONS item 20 keeps "Serial only", and the makefile stopped at `AMHD_MPI=1` until step MP3. Section 11 asked the owner what to change; under PA-01 development may start, and the rest stands until step MP5.
- The frozen proposal (`AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md`, draft 3.1) already fixes an MPI convention: §17, work package P8 and the paragraph "MPI convention when authorized". This design follows it. Section 9 lists every place where it departs or adds.
- The source was read on 28 December 2026 at revision `23afba9`: the two-dimensional solver (`src/meridian_solver.cpp`, 3,014 lines, and its header), the mesh, the output, restart and archive code, the programs under `apps/`, the problem packs, and the AMPS start-up of MPI and OpenMP. Line numbers below are of that revision.
- Costs are measured in step MP0 (Section 2.8). They are development evidence, taken on one machine while its nightly routine ran. Every number still called an estimate is not measured.
- Names of new files, classes, options, tests and rows are working names.

## 1. The short answer

- **What is made parallel:** the two-dimensional solver `MeridianSolver`. The mesh is cut into rectangular pieces by a process grid, and each MPI process advances one piece. The one-dimensional column, the independent references and the archive reader stay serial.
- **The rule at a cut (a seam):** every face and every edge has one owner, as the frozen proposal requires. The owner solves it once and sends the result. So mass, momentum, energy and magnetic flux cross a seam exactly once, and div B stays zero to rounding by construction.
- **Messages:** two layers of ghost cells, then the results of the shared faces, then the voltages of the shared edges. That is three exchanges per evaluation of the spatial operator, and two collective agreements (failure, time step).
- **The result does not depend on the layout.** The fields of a run on any number of processes are meant to equal the serial fields bit for bit. The ledgers agree to rounding, because their sums are formed piece by piece.
- **The serial program does not change.** With one piece the code takes today's operations in today's order, ledgers included. The first step of the work is checked by that: every existing row must come out equal.
- **Outputs:** one process gathers the fields and writes them with the existing writers. The formats do not change, and a restart record is independent of the layout that wrote it.
- **How it is built:** the evaluation is split into phases with exchange points between them. The pieces talk through a small interface with two implementations: one that copies inside one process, and one that uses MPI. The first runs the whole seam logic in the ordinary serial tests, without `mpirun`.
- **OpenMP, planned:** run the pieces of one process on threads, which reuses the same seam logic, and thread the output path. Threading the loops over cells comes last, and only if a measurement shows a gain.
- **Measured (step MP3):** `amhd-run` with one coupled solver on 1,024×256 makes its steps 7.1 times faster on 8 processes and 12.5 times on 16. A whole run of 164 steps with two cuts gains 7.8 times on 16 (Section 6).
- **Measured (step MP0):** one step of the coupled solver on 1,024×256 takes 0.61 s on one core. Eight copies of the serial program side by side keep 89% of their speed, and a small piece costs no more per cell than the whole mesh. Sixteen copies keep 77%. So the machine allows the stepping to scale nearly in proportion up to 8 processes, and to about 14 times on 16.
- **Expected gain:** a cap run that writes a cut every simulated minute is bounded near 9 times at 16 processes, because the file writing stays on one process (5.4% of a serial run).
- **Order:** P8 follows P7 in the frozen proposal, and P7 is not closed. The owner granted the exception for steps MP0 to MP3 (PA-01). The owner's order of 30 December extends it to step MP4 (DECISIONS item 82). Each step still needs a go-ahead; MP0 to MP4 have one.

## 2. What exists

### 2.1 One step of the solver

The step is the two-stage Runge–Kutta scheme of the header of `include/amps_mhd/meridian_solver.hpp`. `Plan` evaluates the operator on the accepted state (`src/meridian_solver.cpp:2363`). `Attempt` forms the first stage, evaluates the operator again, rechecks the Courant bound and forms the candidate (`:2378`). `Commit` swaps the candidate in and books the ledgers and counters (`:2454`). A failed stage discards the candidate whole and halves the step (`:2534`).

One evaluation of the operator (`Evaluate`, `:1002`) does this, in this order:

1. `Recover`: cell primitives from the stored integrals (`:745`).
2. `FillGhostCells`: two layers of ghost cells, radial ghosts first, then the angular ghosts of every row including the ghost rows, "so that the corners follow the angular rule" (`:796`).
3. `Slopes`: limited slopes for the cells and one ghost layer, with the positivity reduction (`:894`).
4. `MarkShockCells`: the sensor of the shock-front switch (`:965`).
5. One Riemann problem per radial face and per conical face (`:1048`, `:1249`).
6. Ghost face data for the edge reconstruction (`:1412`), then one voltage per edge (`:1494`).
7. The curl of the voltages, the cell rates with their sources, the smallest time-step bound, and the ledger rates (`:1737` to `:1975`).

### 2.2 What each quantity needs from its neighbours

| Quantity | Needs | Where |
|---|---|---|
| Slope of a cell | The cell and its four neighbours | `:900` to `:928` |
| Positivity reduction of a slope | The cell's own two slopes | `:915` to `:927` |
| Mark of a cell (sensor) | The four neighbours | `:971` to `:992` |
| State on a radial face | Both cells with their slopes, both marks | `:1048` on |
| State on a conical face | Both cells with their slopes (the radial slope too: the face is evaluated at its own radial centroid), both marks | `:1249` on |
| Voltage of an edge | The data of its two radial and two conical faces, each with a limited slope across the neighbouring faces: conical faces of four rows, radial faces of four columns | `:1536` to `:1585` |
| Update of a cell | Its four face fluxes and four edge voltages | `:1753` to `:1866` |

Two things follow. Two layers of ghost cells are enough for every face that a piece solves. The edge voltages need face data from two rows or columns beyond the piece, and those cannot be rebuilt from two layers of cells: the mark of a cell in the second ghost layer would need a third. Today that face data comes from the boundary rule; at a seam it has to come from the neighbour.

### 2.3 Global quantities

| Quantity | How it is formed today | Property |
|---|---|---|
| Time-step bound | Minimum over the cells (`:1865`) | Exact for any order |
| Failure of a stage | The first failing cell or face in storage order returns its error (`:752`, `:1094` and others) | The error text goes into the restart record (`counters.last_rejection`) |
| Counters (face solves, fallbacks, marked cells and so on) | Integer sums; smallest density and pressure; largest flux imbalance and drift (`:2493` to `:2505`) | Exact for any order |
| Ledger rates of an evaluation | Neumaier compensated sums over the cells in storage order, and over the boundary faces (`:1747` to `:1961`) | Depend on the order of the additions |
| Totals of the state | Compensated sums over the cells in storage order, formed on demand (`:2237`, `:2292`) | Depend on the order |
| Ledger accumulators | One compensated addition of scalars per accepted step (`:2467` to `:2489`) | Sequential in time |
| Boundary audit | Sums over the boundary faces, side by side (`src/meridian_audit.cpp:494` to `:531`) | Depend on the order |

No ledger value, total or counter feeds back into the state. They are bookkeeping.

### 2.4 Outputs and restart

- The programs act only at output times. Between them the loop is inside the library (`AdvanceTo`, `AdvanceLockstep`; `apps/run_meridian.cpp:544`, `apps/run_solar.cpp:516`).
- `amhd-run` on a meridian deck writes a table row (counters and the ledger) and a restart record at every output. On a cap deck it also appends a cut to the series archive.
- A cut needs the whole state on one process: the primitives, one more evaluation of the operator (`SampleOperator`), the divergence of the velocity from the four neighbours, the tracker, the region map, and SHA-256 digests of every file (`src/meridian_series.cpp:469` to `:593`).
- The restart record `amhd-restart-1` holds the whole domain in global index order, with one digest over the record and one over the fields. Its `partition` field accepts one value today, `serial-one-process` (`include/amps_mhd/meridian_output.hpp:69`).
- The archive writer says "MPI is out of scope: one process writes one archive" (`archive/include/amps_mhd/writer.hpp:51`).

### 2.5 What the frozen proposal requires

- **P8:** "Cartesian process grid over physical indices, halo and global owner rules, reproducible reductions, checkpoint and restart tests." It depends on "P7 and separate authority".
- **MPI convention when authorized:** "Assign a global oriented face or edge to the lowest global index of its incident physical cells, independent of rank. Exchange two ghost layers and reconstructed traces, solve each shared face once and communicate identical integrated fluxes. Exchange adjacent face results before constructing one shared edge voltage. Broadcast that voltage to all incident owners. Reduce admissible timestep by minimum and refusal by logical OR, including during correction. Use a fixed global summation order or compensated deterministic tree for ledgers. Restore using global indices, independent of the writer layout. Test the pole, an angular seam through the driver and a shock on an interface."
- **§17:** "compare one and four MPI ranks, changing partition boundaries through the driver and shock. […] commit only on global success. Require identical masks and ownership, full ledgers within §11 limits and normalized field differences within 10⁻¹⁰ on short deterministic controls. Benchmark OpenMP separately."
- **§7:** "If any stage fails, discard the full candidate on every rank."
- **§11:** the flux and CT row is repeated "at both poles and rank seams"; the inventory row "across restart and MPI partition changes".
- **Records:** "compiler and MPI versions, […] launch command, rank and thread layout".

### 2.6 How AMPS sets up MPI and OpenMP

- AMPS starts MPI in `PIC::InitMPI` with `MPI_Init_thread(…, MPI_THREAD_FUNNELED, …)`, and only if MPI is not yet running (`src/pic/pic.cpp:1754`). Its communicator is the global `MPI_GLOBAL_COMMUNICATOR` (`src/general/global.h:16`). Under SWMF that is not `MPI_COMM_WORLD`.
- OpenMP is the hybrid mode: `Config.pl -openmp=on` sets `OPENMP=on`, and the top `Makefile` then adds `-fopenmp`. The number of threads comes from `OMP_NUM_THREADS`.
- The test application already compiles the library with the AMPS MPI compiler: `AMHD_CXX="$(COMPILE.mpicxx)"` (`test/srcAxisymmetricMHD/makefile:115`). The library keeps its own flags, `-std=c++17 -O3 -fno-fast-math -ffp-contract=off`, and uses no `-march`.
- The runner `amps` starts each test program with `fork` and `execvp`, counts every test as one job, and has no notion of a number of processes per test.
- On passion: GCC 9.4, Open MPI 4.0, 18 physical cores. The nightly runs Table tests with `mpirun -np 4` or `-np 8`.

### 2.7 What matters for threads

From the inventory of `include/`, `src/`, `problems/` and `analysis/`:

- No global or static variable is written after start-up. The two registries are guarded by a mutex, and no lookup happens inside an evaluation.
- The face solvers hold no state and allocate nothing on the success path. The problem packs hold no cache. No exception is thrown on the solver path.
- The two face loops have no dependency between iterations. They share two scratch vectors (`ql`, `qr`, `:1039`), four counters and nine early returns of an error.
- The compensated sums are the one order-dependent part (Section 2.3).
- `Primitives()` and `SampleOperator()` are declared `const` but write the solver's work arrays.

### 2.8 Measured cost (step MP0)

**How it was measured.**

- Wall-clock timers at the phase boundaries of one operator evaluation, of one step and of one output, in a copy of the committed library (revision `23afba9`). The checkout is unchanged. The timed and the untimed build give the same archive, file for file and byte for byte.
- The program is the library's pilot, unchanged: the cap deck `examples/solar-cap-1.in` with the shock-front switch, two arms in lockstep, the coupled arm (full transport) and the column arm, each with its recorder. A real cap run has the coupled arm only, so the tables give that arm.
- GCC 9.4, `-O3`, one process pinned to one core of passion (Intel i9-10980XE, 18 cores, 24.8 MiB shared cache).
- **Conditions.** 28 December 2026, 20:09 to 20:50 CST, while the nightly routine ran on the same machine (load 2 to 8). Two identical runs differ by 7%. The numbers are development evidence. The series was repeated on a quiet machine on 30 December (end of this section); the tables below are those of the first series.
- Evidence: `test_output/axisymmetric_mhd/amhd-mp0.lksZceBw/` (the timers as a patch, the scripts, the logs, the tables).

**One step on 1,024×256** (200 steps).

| Quantity | Coupled arm | Column arm |
|---|---|---|
| Wall time of one step | 0.620 s | 0.390 s |
| Per cell and operator evaluation | 1,137 ns | 698 ns |
| The repeated run | 0.665 s | 0.414 s |

- Both arms in lockstep take 1.01 s a step: 519,000 cell steps per second, against 524,000 in the untimed build and 532,000 in the trial of step N4.
- At the start of the drive the mesh needs 1,987 steps per simulated hour. That is 20.5 minutes of one core per simulated hour for the coupled arm.
- Peak memory of the pilot (two arms and recorders): 0.95 GiB.

**Where a step goes** (share of the arm's step).

| Phase | Coupled arm | Column arm |
|---|---|---|
| Riemann problems on conical faces | 29.8% | 5.0% |
| Cell rates, sources and the step bound | 27.0% | 42.9% |
| Riemann problems on radial faces | 17.1% | 28.6% |
| Slopes | 8.4% | 7.0% |
| Edge voltages | 5.5% | 0.4% |
| Effective fluxes (live minus quiet) | 4.3% | 4.1% |
| Recovery of primitives (stage and candidate) | 3.2% | 5.0% |
| Stage combinations | 2.1% | 3.4% |
| Sensor of the shock-front switch | 1.0% | 1.1% |
| Imbalance, drift and edge scale at commit | 0.6% | 0.9% |
| Ghost cells and ghost face data | 0.3% | 0.4% |
| Ledger booking at the boundaries | 0.3% | 0.6% |
| Curl | 0.3% | 0.5% |
| Tag check | 0.1% | 0.2% |

- Six loops over the mesh hold 92% of the coupled arm's step: the two face loops, the cell rates, the slopes, the edge voltages and the effective fluxes.
- **The ledger sums cost 3% of the coupled arm's step** (5% of the column arm's). Measured by a build in which the compensated sum does nothing. Its fields equal those of the full build byte for byte; only the ledger table and the epoch header differ. That also confirms by a run that no ledger value enters the state.

**One output on 1,024×256** (one cut of the coupled arm, 43.5 MB).

| Part | Time | Share |
|---|---|---|
| Archive writer (files and digests) | 1.118 s | 77% |
| `SampleOperator` (one more operator evaluation) | 0.269 s | 18% |
| Ledgers and the ledger table | 0.023 s | 1.6% |
| Tracker, `Detect` | 0.019 s | 1.3% |
| `Primitives` | 0.010 s | 0.7% |
| Velocity and field vectors, div v, div B | 0.010 s | 0.7% |
| Region map | 0.005 s | 0.4% |
| The whole `Append` | 1.456 s | |

- The writer costs about 0.55 s for any cut, plus 12 to 14 ms per megabyte: 0.57 s at 256×64, 0.72 s at 512×128, 1.12 s at 1,024×256, 2.63 s at 2,048×512.
- Sealing the archive at the end takes 1.3 s for both arms.
- What a particle step would need, the primitives and the tracker, is 0.03 s.

**Mesh size and shape** (coupled arm, per cell and operator evaluation).

| Mesh | ns | Mesh | ns | Mesh | ns |
|---|---|---|---|---|---|
| 256×64 | 1,016 | 512×256 (slab) | 1,063 | 1,024×128 (wedge) | 1,062 |
| 512×128 | 1,069 | 256×256 (slab) | 1,096 | 1,024×64 (wedge) | 1,041 |
| 1,024×256 | 1,137 and 1,221 | 128×256 (slab) | 1,081 | 1,024×32 (wedge) | 1,039 |
| 2,048×512 | 989 | 64×256 (slab) | 1,027 | 1,024×16 (wedge) | 996 |

The cost per cell is the same within about 10% for every size and for both shapes of a piece. A slab is the mesh cut in radius; a wedge is the mesh cut in angle. The 64×256 run passed the end of the drive in its last steps, and the pilot refused it after the stepping; its timing is given, and the repetition uses fewer steps.

**Copies side by side.** N copies of the serial program run at once, one core each, each on a piece of the 1,024×256 mesh. This has no parallel code in it. It shows what the machine can give: copies share the memory and the cache, and the processor lowers its frequency when more cores work.

| Copies | Mesh of each | Time alone | Time together | Speed kept |
|---|---|---|---|---|
| 2 | 512×256 | 93.6 s | 95.2 s | 98% |
| 4 | 256×256 | 70.8 s | 74.0 s | 96% |
| 8 | 128×256 | 45.5 s | 51.1 s | 89% |
| 4 | 1,024×64 (wedges) | 45.7 s | 48.3 s | 95% |

Sixteen copies were not run beside the nightly routine; they are in the repetition.

**Three findings beside the question.**

- **Where the arrays lie in memory matters by 9%.** With the C library told to take large arrays from the heap (`MALLOC_MMAP_THRESHOLD_=33554432`), the lockstep step falls from 1.010 s to 0.923 s, and the archive is byte for byte the same. The effective-flux phase gains 41% and the conical faces 14%. On this mesh every array is exactly 2 MiB and gets its own page-aligned mapping.
- **The cell-rate loop costs 180 to 320 ns per cell, depending on the mesh.** It is 180 ns at 256×64 and at 2,048×512, and 310 to 320 ns at 1,024×256. It does not depend on the state (50 steps and 200 steps give the same), and the heap setting does not change it. The loop reads and writes about sixty arrays. The cause is not established.
- **A conical face costs 1.7 times a radial face** (352 against 203 ns per cell). Not examined.

**The repetition on a quiet machine** (30 December 2026, 14:38 to 15:14 CST, nothing else running, load 0.1 at the start; DECISIONS item 81). Same program, same runs, two identical runs differ by 0.4%. It confirms the first series:

- One step of the coupled arm on 1,024×256 takes 0.607 s and 0.604 s (0.620 s and 0.665 s before). No phase has a share that differs by more than 0.3 points from the table.
- One output takes 1.475 s, of which the writer 1.107 s.
- The ledger sums cost 4% of the stepping, and the arrays on the heap save 6% (9% beside the nightly routine).
- A small piece costs 999 ns per cell and evaluation at 64×256 and at 1,024×16, against 1,112 ns for the whole mesh.

| Copies | Mesh of each | Time alone | Time together | Speed kept | All copies against one process on the whole mesh |
|---|---|---|---|---|---|
| 2 | 512×256 | 93.5 s | 95.2 s | 98% | 2.1 times |
| 4 | 256×256 | 70.5 s | 74.0 s | 95% | 4.0 times |
| 8 | 128×256 | 45.0 s | 50.7 s | 89% | 7.8 times |
| 16 | 64×256 | 15.7 s | 20.3 s | 77% | 14.5 times |
| 4 | 1,024×64 (wedges) | 46.7 s | 48.0 s | 97% | 4.1 times |
| 16 | 1,024×16 (wedges) | 21.4 s | 28.9 s | 74% | 13.6 times |

The last column is larger than the speed kept, because a small piece is cheaper per cell than the whole mesh. It is what the machine allows a run without any cost of messages.

**The longest runs** are of this solver. In the formal run of stage B the one-arm cap runs on 1,024×256 took 4,960 to 5,608 s, and DECISIONS item 38 estimates the 2,048×512 case at about 12 hours serial. The others are the wall test, the magnetic ring on 512×1,024 and the torsional wave (85 minutes in the trial of step N4).

## 3. Rules of the design

1. **One writer.** Every cell, face and edge of the global mesh has exactly one owner piece. Only the owner computes it.
2. **One value.** A stored value that two pieces hold is computed once, by its owner, and copied: the fluxes through a seam face, the voltage of a seam edge, the magnetic flux of a seam face, and the problem's data on it. The one exception is the slope and the mark of a ghost cell, which a piece recomputes from the exchanged cells (Section 4.5; PA-05).
3. **Layout-independent fields.** The stored state after any number of steps is the same bit pattern for every layout, and equal to the serial one.
4. **Serial unchanged.** With one piece, every operation and its order are today's, ledgers included.
5. **Atomic steps.** A candidate is committed only when every piece accepts it. A failure on one piece is a failure on all, with the same error text as the serial program gives.
6. **Deterministic bookkeeping.** For a given layout, every ledger value is reproducible bit for bit. Between layouts it may differ by rounding, never by more.
7. **No MPI in the core.** The solver sees an interface, not MPI. The library never starts or stops MPI and never uses `MPI_COMM_WORLD` on its own.
8. **Nothing hidden.** A capability that the parallel path does not cover is refused with a message, not approximated.

## 4. The MPI design

### 4.1 Scope

In scope: `MeridianSolver` with every boundary kind, transport mode and option it has today; the lockstep of several solver objects; the programs `amhd-run` for meridian and cap decks.

Out of scope: the planar column (`src/planar_column.cpp`; its face loop carries a value from one face to the next, and its runs are short); everything under `reference/`, which stays an independent oracle; the archive reader; any link to AMPS particles or to the SEP model, which remain separate decisions (DECISIONS items 20 and 46).

### 4.2 Pieces and the process grid

- The global mesh has `nr × ntheta` cells. A **process grid** `pr × ptheta` cuts the radial index range into `pr` consecutive parts and the angular range into `ptheta` parts. A **piece** is one rectangle `[i0, i1) × [j0, j1)` of cells.
- The cuts are computed from `nr`, `ntheta`, `pr` and `ptheta` alone, by one function, so every process and every later restart finds the same cuts. Parts differ by at most one row or column.
- A piece must have at least four cells in a direction that is cut, twice the ghost depth.
- The default grid is `P × 1`, radial slabs. The storage order is radial-major, so a slab is one contiguous block, and its messages are whole rows. The caller may give another grid; the ring on 512×1,024 would use angular cuts.
- **Geometry.** `MeridianMesh` stores only one-dimensional tables. Every piece keeps the global mesh and reads it through a window that shifts the indices. No geometric number is recomputed, so none can differ. The padded coordinates of the ghost rows (`:510` to `:566`) are the true coordinates of the neighbour's cells at a seam, and today's mirror rule at a physical boundary.
- Each of the four sides of a piece is either a physical boundary, with today's rule, or a seam.
- **As built in step MP2a** (DECISIONS item 71): `MeridianLayout` (`amps_mhd/meridian_layout.hpp`). Part `a` begins at the cell `floor(a n / parts)`. The class serves any process grid; the solver accepts `P × 1` and refuses a cut in angle until step MP2b.
- **As built in step MP2b** (DECISIONS items 75 and 76): the solver accepts any grid `pr × ptheta`. The limit is at least four cells per part, and one part in a direction whose boundaries are periodic.
- **As built in step MP3** (DECISIONS items 79 and 80): piece `n` lives in process `n`. There may be more processes than pieces; those take part in every agreement and hold no cells. This serves a caller who does not choose the number of processes (Section 12.2). Without `--grid`, `amhd-run` takes radial slabs, one for each process, but no more than `nr`/4.

### 4.3 Ownership

The frozen rule, "the lowest global index of its incident physical cells", gives for a piece `[i0, i1) × [j0, j1)`:

| Object | Owned by the piece |
|---|---|
| Cell `(i, j)` | `i0 ≤ i < i1`, `j0 ≤ j < j1` |
| Radial face `(i_f, j)` | `i0 < i_f ≤ i1`, and `i_f = 0` when the piece touches the inner boundary |
| Conical face `(i, j_f)` | `j0 < j_f ≤ j1`, and `j_f = 0` when the piece touches the lower boundary |
| Edge `(i_f, j_f)` | `i0 < i_f ≤ i1` and `j0 < j_f ≤ j1`, with the same two additions |

So a piece owns the faces and edges on its outer and upper seams, and receives those on its inner and lower seams.

```text
         piece A: rows up to i1-1          |       piece B: rows from i1
   cell (i1-2, j)      cell (i1-1, j)   face i1    cell (i1, j)    cell (i1+1, j)
                                        owner: A
   A solves face i1 and the edges on it.  B receives the fluxes and the voltages.
```

Both pieces store the magnetic flux of a seam face, because both need it for the field of their cells. Each advances its copy with the owner's voltages, the same operation on the same numbers. A test compares the two copies bit for bit (Section 5).

### 4.4 One evaluation of the operator

| Phase | What a piece does | Exchange after it |
|---|---|---|
| A | Recovers its cells | Agreement 1: has any piece failed? |
| X1 | | Cells: two rows to each radial neighbour; then two columns to each angular neighbour, ghost rows included. Physical sides take today's rule. |
| B | Slopes of its cells and of one ghost layer. Marks of its cells, and of the first ghost layer on its outer and upper seams. | |
| C | Solves its owned faces | |
| X2 | | Face results. To the piece across each owned seam face: the raw and the effective fluxes, the tag fluxes, the toroidal induction flux, the bounding speed and the flags. To both neighbours of each seam: the edge data of two rows of conical faces (two columns of radial faces). |
| D | Fills ghost face data on physical sides by today's rule. Builds the voltages of its owned edges. | |
| X3 | | Voltages of seam edges, to the outer neighbour, then to the upper neighbour including what was just received. The corner edge reaches the diagonal piece that way. |
| E | Curl, cell rates, sources, its smallest step bound, its partial ledger sums | Agreement 2: failure, and the minimum of the step bound |

- The two passes of X1 reproduce the order of `FillGhostCells`: radial first, then angular over the padded rows. A corner ghost cell therefore gets the value it has in the serial program.
- With radial slabs each exchange is one message to each of two neighbours. For 1,024×256 the three exchanges carry about 0.2 MB per seam and evaluation (an estimate from the array sizes).
- The quiet pass of the equilibrium-preserving mode runs the same phases once at the start. Its stored fluxes and voltages of seam faces and edges are copied the same way.
- Every piece completes every exchange, also after a local failure. It then sends a marker in place of data. No piece waits for a message that never comes.
- **As built in step MP2a:**
  - The owner of a face forms its effective fluxes before X2, and the owner of an edge its applied voltage before X3. With one piece this moves two blocks of statements past others that do not touch the same values. The flags of a face are then not needed by the receiver and are not sent.
  - The quiet pass sends the face results and the edge data, and no voltages: each stored voltage is subtracted by the owner of its edge alone.
  - A piece that has failed sends what its arrays hold. No marker is needed while the pieces share one process, because the agreement that follows discards the evaluation on every piece.
  - What a piece neither computes nor receives is set to NaN at the start, so that its use cannot pass unnoticed.
- **As built in step MP2b:**
  - *Every exchange has the two passes that the table gives to X1 and X3:* all radial seams, then all angular ones. The second pass sends what the first brought. Three exchanges depend on that order: the cells, the voltages, and the flux function at the start. A transport with messages must therefore finish the first pass before it sends the second.
  - Across a radial seam a piece sends only what it owns. Behind a lower seam its rows of conical faces and edges begin at the second one, because the first belongs to the piece on the other side of that seam.
  - The marks of the first ghost row beyond an outer seam and of the first ghost column beyond an upper seam are kept apart. No owned face needs the mark of the cell beyond both.
  - An angular seam sends one run of bytes per radial row and array, where a radial seam sends whole rows. In one process that costs little. Step MP3 packs the runs of an exchange into one message for each neighbour, as Section 4.10 plans.
- **As built in step MP3:**
  - One exchange is at most two rounds of messages, one for each pass. In a round a process sends one message to each neighbour across its seams of that direction, with everything that crosses there, and unpacks what it receives before the next round.
  - Every process completes every exchange, also after a failure of its own. As in one process no marker is sent; the agreement that follows discards the evaluation.
  - When the solver is created, the two processes at a seam compare their lists of runs (number, bytes, sequence of the lengths) for every exchange. A difference is refused at once.

### 4.5 Why these exchanges are enough

- **Faces.** A face reads its two cells with their slopes and marks, its own magnetic flux, and the quiet and reference values of that same face (`:1048` to `:1411`, `:1659` to `:1736`). An owned face on the outer seam lies between the piece's last row and the neighbour's first row. Its right state needs the slope of the neighbour's first row, which needs the neighbour's second row: ghost layers one and two. The mark of the neighbour's first row needs the same cells. Nothing reaches a third layer.
- **The trace of the neighbour's cell is recomputed, not received.** It is the same function of the same numbers that the neighbour applies to its own cell, compiled without fast-math and without contraction. The fluxes and voltages do not rely on that: they have one writer. Section 9 records this as a departure in wording, and Section 5 tests it.
- **Edges.** An owned edge on the outer seam needs conical faces of the two rows on each side. Two of those rows belong to the neighbour, and X2 brings their edge data. The same holds for radial faces across an angular seam. No face in that data is owned by a diagonal piece, so X2 needs one pass.
- **Updates.** A cell in the first row of piece B needs the flux of the seam face (X2), and the voltages of its two seam edges (X3).

### 4.6 Time step, rejection and errors

- **Time step.** Agreement 2 takes the minimum of the pieces' bounds. A minimum is exact, so the step is the serial one. The recheck of the second stage uses the same agreed bound.
- **Rejection.** Agreement 1 and Agreement 2 decide for all pieces. Every piece discards the candidate, or every piece commits.
- **Which error.** The serial program reports the first failure in its loop order. The pieces reproduce that: each reports its first failure as a phase number and a global index, and the smallest pair wins. The winning piece sends the complete error, so every piece returns the same code, index and text. The text is part of the restart record, so this keeps the record's rejection history equal to the serial one.
- **Errors that end the step.** Invalid input, a missing capability and an incoming characteristic at an outflow boundary end the step on every piece with the accepted state unchanged, as today.
- **The test hook `stage_fault`.** It is asked on one piece and its answer is sent to all.
- **As built in step MP2a:** a failure is ordered by the number of the loop in which it occurs, in the order of the serial program, and by the position in that loop counted over the whole mesh. A phase number is too coarse, because one phase has several loops that can fail. The driver asks `stage_fault` once.
- **As built in step MP3:** both agreements are one reduction of two numbers, the smallest failing loop and the smallest bound. Only after a failure do further messages follow: the smallest position in that loop, the process that has it, and its complete error, with code, operation, text, index, step and stage. `stage_fault` is asked on the root.

### 4.7 Ledgers, counters and the audit

- **Ledger rates.** Each piece forms today's compensated sums over its own cells and over the boundary faces it owns, in its own storage order. At `Commit` the pieces send these partial sums to one process, the root. The root adds them in the order of the pieces with a compensated sum, and then applies today's formulas. This is the "compensated deterministic tree" of the frozen proposal. With one piece it is today's sum.
- **What that costs in agreement.** A ledger value of a run on several pieces can differ from the serial value in its last digits. The gates of §11 are many orders above that. Rule 3 is not affected, because no ledger value enters the state.
- **Totals of the state** are formed the same way when a ledger is read.
- **Counters.** Integer counts are added, each face and edge counted by its owner; smallest and largest values are taken. All are exact, so the counters equal the serial ones.
- **The boundary audit.** Each piece rebuilds the transfers of the boundary faces it owns from its own work arrays. The sums go to the root as partial sums; the worst entry is chosen by value and then by the serial loop position.
- **The fixed sector.** The face that closes the sector is booked by its owner. A piece knows its global angular indices, so `sector_cells` keeps its meaning.
- The root holds the ledgers, the audit and the global counters. Other pieces hold only what they need to step.

- **As built in step MP2a, two points differ.**
  - *Totals of the state are summed over the cells in the storage order of the whole mesh.* Partial sums would break Section 4.9: `Restore` compares the initial and the quiet inventory of a record bit for bit, so a record written by one layout would be refused by another. With radial slabs the pieces follow each other in storage order, and the sum runs through them. In step MP3 this needs the cell values on the root, or the running sum passed from process to process; it is needed at the start and when a ledger is read, not in a step.
  - *The audit collects its entries, not sums.* A boundary has at most `2 (nr + ntheta)` faces. The comparison then runs over the boundary of the whole mesh as in the serial program, and its sums and its worst entry are the serial ones.
- **As built in step MP2b:**
  - *The storage order of the mesh runs through all pieces of a radial part in every row.* The totals of the state are summed that way. For step MP3 this decides between the two ways named above: with an angular cut a running sum would pass from process to process once per row, so the root should receive the cell values.
  - *The total of a boundary side is a sum of partial sums when several pieces share the side.* With an angular cut that is true of the inner and the outer side as well.
  - The closing face of the fixed sector is booked by the piece that owns it, also when it lies on a seam.
- **As built in step MP3, two points differ.**
  - *The books are kept on every process, not on the root alone.* When a step is accepted, every process receives the partial sums, counts and extremes of all pieces, 3.6 kB for each, and the entries of the audit when that is on. All book the same numbers in the same order and hold the same ledgers. The calls that return them need no message.
  - *Totals of the state are formed on the root,* which gathers the cells of the mesh, sums them in storage order and sends the sums to all. They are formed once for a state, when a ledger is asked for.

Two alternatives were weighed and are not recommended:

| Alternative | What it gives | Why not |
|---|---|---|
| Pass the running sum from piece to piece in storage order | Ledger values equal to the serial ones bit for bit | The sum becomes a chain through all pieces. Step MP0 measured it at 3 per cent of the coupled solver's step, which would bound the speed-up near 30. |
| An exact accumulator (the sum rounded once) | Ledger values independent of the layout | New numerical code in the bookkeeping, and the serial ledgers would change in their last digits. |

### 4.8 Boundaries, options and test hooks

- **Physical boundaries** keep today's code. An axis, an inflow, an outflow, a mirror wall or an exterior boundary is handled by the pieces that touch it.
- **Periodic boundaries** exist on the Cartesian slab only. Across a direction that is cut they are refused in the first version (`Code::unsupported`). Across a direction that is not cut they work as today.
- **Column mode** needs no change: conical faces carry nothing, with or without a seam.
- **Options that name an index** (`force_two_wave_radial_face`, the test list of marked cells, the fault controls at the middle of the mesh) keep global indices. Every piece that holds the named element applies the option, the owner and the holder of a copy alike.
- **Lockstep.** All arms share one layout. The step is the minimum over arms and pieces, and one rejection rejects all.
- **Problem packs** are constructed on every piece from the same deck. Their callbacks are pure, which the header already requires.

### 4.9 Start, restart and outputs

- **Start.** Each piece builds its own cells by quadrature and its owned faces from corner values of the flux function. What both pieces hold on a seam face, the initial magnetic flux and the problem's reference mass flux, is computed by the owner and copied once. The checks of `Setup` and `Initialize` run on every piece, and a refusal on one is a refusal on all.
- **Restart records.** The root gathers the state by global index and writes the record with today's writer. The record format does not change. A record restores into any layout, and into the serial program. The `partition` field gets a second accepted value for a record written by a decomposed run; the writer's layout goes into the run manifest, not into the record's identity.
- **What is equal.** The field digest of a record equals the serial one. The record digest does not, when the ledger accumulators differ in their last digits.
- **Series archive and tables.** The root gathers the state and the sampled operator at every output and runs today's recorder, tracker and writer on the global arrays. One process writes one archive, as the writer requires.
- **As built in step MP2a:** the flux function at the corners of a seam is exchanged, not the flux of its faces; both pieces form the flux from the same corner values. The record names its partition `serial-one-process` as before, because the pieces live in one process; the second value is left to step MP3.
- **As built in step MP2b:** the value at the corner of four pieces reaches the diagonal one in the second pass, as a voltage does (Section 4.4).
- **As built in step MP3:**
  - `Snapshot` gathers a record on the root; on another process it returns an empty one, which the writer of restart bundles refuses. `Restore` reads the root's record: the root checks it, deals every piece its part and sends the books to all.
  - The second value of `partition` is `decomposed-whole-mesh`. The cuts of a series written by a run on several pieces have the scope token `stage-B:experimental:decomposed:nonrotating`. A run that continues a bundle with this partition keeps both, whatever its own layout: its ledgers contain the sums of the cut run.
  - The recorder of the series archive is called by every process. Primitives and the operator are computed by the pieces and gathered; the tracker, the region map and the writer run on the root.
- **Cost of the gather.** One cut is 43.5 MB on 1,024×256, about once per 33 to 100 steps. The root needs the memory of the global arrays at an output.

### 4.10 Structure of the code

| Part | Role |
|---|---|
| `Piece` | Today's `Impl`, working on a window of the global mesh. Its loops and arithmetic are unchanged. `Evaluate` is split into the phases A to E. |
| `Layout` | The process grid, the cuts, the neighbours and the ownership tests |
| `Transport` (interface) | The exchanges X1 to X3, the two agreements, and the gathers to the root |
| `LocalTransport` | All pieces in one process; an exchange is a copy |
| `MpiTransport` | One piece per process; an exchange is a set of messages on a communicator |
| `Driver` | Runs the phases in order over the pieces and the transport. It holds the stepping loop, the ledgers on the root and the public calls. |

- The core library contains everything but `MpiTransport`, and needs no MPI header. With one piece the driver calls the phases in a row, which is today's `Evaluate`.
- `LocalTransport` is not only a test device. It lets the ordinary serial tests, the sanitizer build and a debugger run every seam, every ownership rule and every agreement in one process. It is also the base of the OpenMP plan (Section 7).
- **As built in step MP1** (draft 1.2; DECISIONS item 69). The piece is `struct Piece` in `src/meridian_solver.cpp`, and it reads the mesh through `MeridianWindow` (`amps_mhd/meridian_window.hpp`). The driver is `MeridianSolver::Impl`. The interface is `MeridianPieceTransport` (`src/meridian_transport.hpp`); the name `MeridianTransport` was taken by an option of the solver. The only transport is `MeridianOnePieceTransport`, for a mesh in one piece. `Layout`, `LocalTransport`, `MpiTransport` and the gathers do not exist, and the interface does not yet say how a transport reaches the arrays of a piece: that is defined in step MP2, with the first transport that has a seam.
- **As built in step MP2a** (draft 1.3; DECISIONS items 71 and 72). A piece shows itself to a transport as a `MeridianSeamPiece`: for every exchange and side it lists the runs of bytes to send and to receive. A transport copies runs, or packs them into messages, and knows no physics. `MeridianLocalTransport` serves all pieces of one process and replaces `MeridianOnePieceTransport`. The driver holds the pieces, the agreement on a failure, and the gathers (`Gather`, `CellSum`, `MergedRates`, `AppliedEntries` in `src/meridian_solver.cpp`). `MpiTransport` does not exist.
- **As built in step MP3** (draft 1.5; DECISIONS items 79 and 80). `MpiTransport` became two layers. `ProcessGroup` (`amps_mhd/process_group.hpp`) is an interface of the core for what the library needs of several processes: messages between two, the smallest of numbers, a copy from one to all, blocks from all to all. `MeridianMessageTransport` (`src/meridian_transport.hpp`) packs what crosses a seam and uses that interface. The library `amhd_mpi` (`mpi/`) implements the interface on a communicator and knows nothing of meshes. The packing and the agreements therefore need no MPI, and `amhd-run` and the recorder use the same few operations. The gathers are part of the driver.

### 4.11 The interface, and use from AMPS

- `MeridianSolver::Create` and `Restore` gain one optional argument, the layout with its transport. Without it the solver is one piece, as today.
- In a decomposed solver `AdvanceTo`, `Step`, `StepToward` and the lockstep calls are collective: every process calls them with the same arguments.
- The accessors that return whole-mesh data (`Snapshot`, `Primitives`, `SampleOperator`, `LastStepFluxes`, the ledgers, the audit report, the counters) become collective too. They return the global object on the root. A call on another process returns an explicit "not on this process" result. `solution()` returns the local piece; the layout says where it lies.
- `MakeMpiTransport(MPI_Comm, grid)` lives in a separate small library and header. It duplicates the communicator it is given, so its messages cannot meet the application's. It asks for no more than `MPI_THREAD_FUNNELED`, which is what AMPS requests.
- An AMPS application would pass `MPI_GLOBAL_COMMUNICATOR`, or a part of it. That use is a later decision; this design only keeps it possible.
- **As built in step MP2a:** the optional last argument of `Create` and `Restore` is the layout alone. All pieces are in the calling process, so every accessor returns the whole mesh. `solution()` of a cut solver returns a copy that the call brings up to date.
- **As built in step MP3:**
  - `Create` and `Restore` take the layout and, as a last optional argument, the group: `MakeMpiProcessGroup(MPI_Comm)` from the library `amhd_mpi`. It duplicates the communicator and never starts or stops MPI.
  - What the caller gives (mesh, names, options, start time, layout, target times) is compared between the processes and refused on all of them when it differs. Without this a mistake would show as a run that waits forever.
  - Collective, with the result on the root: `Snapshot`, `Primitives`, `SampleOperator`, `LastStepFluxes` and the new `WholeSolution`. Elsewhere they return an error that says so. Collective, with the result everywhere: the ledgers and `Imbalance`. Without a message, everywhere: the counters, the totals of the sides, the audit report, and the new `time_s` and `generation`.
  - `solution()`, `quiet_solution()` and `heating_W()` return what the calling process holds, its piece.
  - A failure of MPI ends the program. After an exception in one process the application must end the others.

### 4.12 Build

- `AMHD_MPI=0` (the default) builds exactly today's targets. `AMHD_MPI=1` adds the library `amhd_mpi` and makes `amhd-run` accept a process grid. It requires `AMHD_CXX` to be an MPI compiler.
- The flags stay `-O3 -fno-fast-math -ffp-contract=off`, with no `-march`. Rule 3 depends on them: the same expression must give the same bits on every process.
- All processes of a run must use the same executable on the same processor type. The mathematical library may choose different code on different processors.
- **As built in step MP3:** as designed. The default of `AMHD_CXX` is `mpicxx` when `AMHD_MPI=1`, and make stops when the compiler does not find `mpi.h`. The C++ bindings of MPI are not used. The processes of `amhd-run` compare the digests of their executable files.

### 4.13 Records

The run manifest gains the process grid, the cuts, the number of processes, the MPI library version and the host names. The restart record's identity does not change.

- **As built in step MP3:** `amhd-run-manifest-4`, with the partition of the bundles it writes and of the one it was resumed from. It is written by a run on several processes, and by a run on one that continues a bundle of a cut mesh. Any other run on one process writes version 3, so that its files are those of the program without MPI.

## 5. Verification

The checks compare a decomposed run with the single-piece run of the same problem. The single-piece run is the reference because step MP1 shows it equal to today's program.

**Proposed rows (working names; none exists, and none is run before the owner has approved the list and the gates).** They would form a new experimental group, `parallel`, with its own inventory. No existing inventory changes.

| Row family | What it judges | Proposed gate |
|---|---|---|
| `window.geometry` | The window returns the global mesh's numbers | Exact |
| `layout.ownership` | Every cell, face and edge has exactly one owner, for a list of grids with uneven cuts | Exact count |
| `fields.identical.<case>` | Every stored array of the state after a fixed number of steps | Equal bit for bit (field digest) |
| `masks.identical.<case>` | Marked cells, switched faces, fallback flags, two-wave edges | Equal |
| `counters.identical.<case>` | Every counter | Equal |
| `seam.copies` | The two copies of each seam face flux | Equal bit for bit |
| `seam.trace` | The neighbour's trace as recomputed by the owner, against the neighbour's own | Equal bit for bit |
| `seam.flux_ct` | Flux imbalance and drift in the cells along a seam (§11, "rank seams") | The gates of §11 |
| `ledger.closure.<case>` | Every ledger of the decomposed run (§11, "MPI partition changes") | The gate of §11 |
| `ledger.difference.<case>` | Decomposed ledger against the serial one, over the scale | Diagnostic |
| `rejection.global` | A stage fault on one piece: all retry; state and rejection text | Equal to serial |
| `error.identity` | Failures injected in two pieces at once: code, index, text | Equal to serial |
| `restart.layout_change` | Written by layout A, continued by layout B and by one piece | Fields equal to the uninterrupted run |
| `partition.pole`, `partition.driver_seam`, `partition.shock_seam` | The three situations the frozen proposal names | As `fields.identical` |
| `mpi.<…>` | The families above through MPI on 1, 2, 3 and 4 processes, and "one and four MPI ranks" of §17 | The same gates |
| `scaling.<…>` | Steps per second against the number of processes | Diagnostic |

- **Cases:** the fixtures that the groups `meridian` and `solar` already use, run for a short fixed number of steps: constant state, the one-dimensional limits on the slab, the torsional wave, the magnetic ring, the pulse in the equilibrium-preserving mode, the cap drive with tags and the shock-front switch, column mode, and a lockstep pair.
- **Gate for the fields.** The frozen proposal asks for a normalized difference within 10⁻¹⁰. This design aims at exact equality, which is stricter and is the sharpest test of a seam: one wrong ghost value changes a bit. The owner chooses the gate (PA-07).
- **Fault controls.** At least one row must fail when a defect is planted: a ghost row taken from the wrong neighbour, a seam face solved by both pieces, a voltage not sent.
- **Sanitizers.** The in-process rows run in the sanitizer build. The MPI rows run once under the address sanitizer by hand.
- **The test runner** needs a key for the number of processes of a test, so that it counts the cores, and the name of the MPI launcher. As built in step MP4: the key `processes N` and the variable `launcher` in `test/srcAxisymmetricMHD/main.cpp` and `tests/test_table.txt`.

## 6. Expected performance

From the measurement of Section 2.8. What is computed from it and not itself measured is called a bound or an estimate.

- **Stepping.** One evaluation of the coupled solver on 1,024×256 takes 0.30 s on one core, so about 19 ms on each of 16 processes. Three exchanges and two agreements should cost well under a millisecond on one node (an estimate). Nothing is computed twice, and a small piece costs no more per cell than the whole mesh.
- **What the machine allows.** Eight copies side by side keep 89% of their speed. Sixteen keep 77%. Because a small piece is cheaper per cell, eight copies together do 7.8 times and sixteen 14.5 times the work of one process on the whole mesh. That is the bound of this machine for the stepping.
- **What stays on one process.** In a cap run that writes a cut every simulated minute, 33 steps at the start of the drive, the output is 1.46 s against 20.5 s of stepping. Of the output, `SampleOperator` is an operator evaluation and is done by the pieces. The rest, 1.19 s, stays on the root: 5.4% of the serial run. Nearly all of it is the archive writer.

| Processes | Bound for a cap run with a cut every 33 steps | With the machine's 89% at 8 |
|---|---|---|
| 4 | 3.4 | |
| 8 | 5.8 | 5.4 |
| 16 | 8.8 | |
| 32 | 12.0 | |

- **A run that writes no cut at each coupling** (Section 12) has only the primitives and the tracker on the root, 0.03 s. Read at every MHD step, that is 4.6% of the serial run and bounds the gain near 9.5 at 16 processes. Read once in 33 steps it is 0.15%, and the bound is the machine's.
- **Measured in step MP3** (30 December 2026, 15:15 to 15:30 CST, no nightly routine and no other run; mean of two rounds; DECISIONS item 80). `amhd-run` with one coupled solver on 1,024×256, one process on each core, 164 steps with two cuts and one restart bundle. The time of a step is the difference between this run and one of 32 steps, divided by 132, so it is free of start-up and output.

| Processes | Grid | One step | Gain | Copies without messages (Section 2.8) | Whole run | Gain |
|---|---|---|---|---|---|---|
| 1 | 1×1 | 0.543 s | | | 97.3 s | |
| 2 | 2×1 | 0.280 s | 1.9 | 2.1 | 52.6 s | 1.9 |
| 4 | 4×1 | 0.150 s | 3.6 | 4.0 | 30.0 s | 3.2 |
| 4 | 2×2 | 0.146 s | 3.7 | | 29.4 s | 3.3 |
| 8 | 8×1 | 0.077 s | 7.1 | 7.8 | 17.8 s | 5.5 |
| 8 | 4×2 | 0.075 s | 7.3 | | 18.0 s | 5.4 |
| 12 | 12×1 | 0.054 s | 10.1 | | 14.2 s | 6.8 |
| 16 | 16×1 | 0.044 s | 12.5 | 14.5 | 12.4 s | 7.8 |
| 16 | 8×2 | 0.043 s | 12.7 | | 12.6 s | 7.7 |
| 16 | 4×4 | 0.048 s | 11.4 | | 12.8 s | 7.6 |
| 18 | 18×1 | 0.045 s | 11.9 | | 12.7 s | 7.7 |
| 18 | 6×3 | 0.044 s | 12.4 | | 12.5 s | 7.8 |

- **What the table says.** The stepping reaches about nine tenths of what the machine gives to copies that exchange nothing. More than 16 processes bring nothing on this machine and this mesh. Cuts in angle are as good as cuts in radius. The part of the run outside the stepping takes 8.3 s on one process and 5.3 s on 16; it is what holds the whole run at 7.8 times. The two rounds differ by at most 4% up to 8 processes and by up to 11% on 18.
- **Uneven load.** The pieces on the inner boundary also evaluate the inflow quadrature. With radial slabs that is one piece. If a measurement shows it matters, the cuts can be weighted; the function of Section 4.2 is the one place to change.
- **Who gains.** The cap campaign and the wall test gain most. Test programs that drive the solver themselves gain only if they are given a layout, which is a change of those programs and is not proposed here.
- **Gains that need no parallel code.** The placement of the arrays is worth 9% with unchanged results, and the cell-rate loop may hold more (Section 2.8). Neither is part of the steps of Section 8; each would be a change of the serial solver with its own check.

## 7. The plan for OpenMP

The frozen proposal says "Benchmark OpenMP separately". The plan has four steps, each after the MPI steps it builds on.

1. **OMP1, measure.** Profile the serial solver and the decomposed solver: the share of the face solves, the reconstruction, the edge voltages, the sums, and the output path. Decide the next steps from the numbers. Step MP0 gave the serial shares (Section 2.8): the face loops are 47% of a step and the cell-rate loop 27%, so the loops over rows are where threads would work.
2. **OMP2, pieces on threads.** One process holds several pieces through `LocalTransport`, and a thread team runs each phase over the pieces. The exchanges are copies between phases.
   - This reuses the seam logic that the MPI steps have verified. No loop over cells gets a directive.
   - The pieces share nothing that is written, except the exchange buffers between phases. The mesh, the problem pack and the registries are read only.
   - The result does not depend on the number of threads, ledgers included, because the layout of the pieces fixes every sum.
   - In a hybrid run each MPI process cuts its own piece into sub-pieces. All MPI calls stay on the main thread between phases, which is `MPI_THREAD_FUNNELED`.
3. **OMP3, the output path.** Thread the root's work at an output: the recovery of primitives, the tracker's fits column by column, and the digests of independent files. This attacks the bound of Section 6.
4. **OMP4, loops inside a piece, only if OMP1 shows a gain.** The rules would be:
   - whole rows per thread, with a static schedule;
   - the scratch vectors private to a thread;
   - counters by integer reduction, minima and maxima by reduction;
   - no early return inside a parallel loop: each thread keeps its first failure, and the smallest index wins afterwards;
   - compensated sums formed row by row and then over the rows in order. That changes the last digits of the ledgers against today's order, so it would be a decision of its own.

What OpenMP needs before any of it: a thread-sanitizer variant of the build; the rule that no solver or correction is registered while a solver steps; and the rule that `Primitives()` and `SampleOperator()` are not called on one solver from two threads.

Build: `AMHD_OPENMP=1` adds `-fopenmp`. The AMPS test application would set it when `Config.pl -openmp=on` was given.

## 8. Steps

Steps MP0, MP1, MP2a, MP2b, MP3 and MP4 are done. For step MP4 the owner approved a list of rows and gates before the programs were written, `PARALLEL_TEST_PROPOSAL_v1.md` (item 83), and seven changes of it after the first runs (items 84 and 85). No other step is started. Each needs the owner's go-ahead, and each ends with a report of its checks.

| Step | What | Check that ends it |
|---|---|---|
| MP0 | Measure the serial solver: shares of the phases, of the sums and of the output path | A table of measured shares in place of the estimates of Sections 2.8 and 6. **Done on 28 December 2026 beside the nightly routine, and repeated on a quiet machine, with 16 copies, on 30 December (DECISIONS items 66 and 81).** |
| MP1 | Restructure without changing behaviour: the phases, the window, the `Transport` interface with one piece | Every row of every group equal to the last development run in every required field; restart records byte for byte equal; no compiler warning; the sanitizer build passes. **Done on 29 December 2026 for the tier `nightly` and the group `bounded`, 186 of the 199 tests: no row and no written number differs from the committed library. A restart record names the executable that wrote it, so its record files are equal byte for byte and one line of its root file differs (DECISIONS items 68 and 69). The 13 long tests of the group `solar` were run on 29 and 30 December 2026 and are equal as well (item 77).** |
| MP2a | Pieces in one process, radial seams | The in-process rows of Section 5 for grids `P × 1`. **Done on 29 December 2026 (DECISIONS items 71 and 72). For every number of pieces tried, up to the largest that a mesh allows, the state, the counters, the errors and the restart are equal bit for bit to those of one piece, and the ledgers differ by at most 6e-16 of their scale. In one piece the solver reproduces the committed library on the tier `nightly` and the group `bounded`. The checks are development programs; no row of Section 5 is registered.** |
| MP2b | Angular seams and corners | The same rows for grids `pr × ptheta`, with the pole and the driver seam. **Done on 30 December 2026 (DECISIONS items 75 and 76). For every grid tried, up to the finest that a mesh allows, the state, the counters, the errors and the restart are equal bit for bit to those of one piece, and the ledgers differ by at most 1.1e-15 of their scale. In one piece the solver reproduces the committed library on the tier `nightly` and the group `bounded`. The checks are development programs; no row of Section 5 is registered.** |
| MP3 | `MpiTransport`, the build switch, `amhd-run` under an MPI launcher, the root's outputs, restart across layouts, the manifest | The MPI rows on 1, 2, 3 and 4 processes on passion. **Done on 30 December 2026 (DECISIONS items 79 and 80). On 1, 2, 3, 4, 6 and 9 processes the state, the counters, the errors and the restart are equal bit for bit to those of one piece, and the ledgers differ by at most 1.2e-14 of their scale. The same holds for the outputs of `amhd-run` on 1,024×256 with up to 18 processes. The program without MPI reproduces the committed library. The checks are development programs; no row of Section 5 is registered.** |
| MP4 | The group `parallel` in the test table and the inventory; the runner's key for processes; documentation in the MANUAL | The group's receipt; the lists of the other groups unchanged. **Done on 31 December 2026 (DECISIONS items 82 to 85 and 90). There are two groups: `parallel`, 67 rows in one process, and `parallel-mpi`, 74 rows on 1 to 4 processes. All rows pass and both receipts pass. The other tests are listed as before, and the tier `nightly` gives the statuses and values of step MP3. Of 258 planted defects, 18 are not found; none of them is known to change the state of the solver.** |
| MP5 | A formal run and the owner's decision on parallel operation (row 14) | The owner's |
| OMP1 to OMP4 | Section 7 | Section 7 |

The nightly routine is not part of these steps. Adding parallel tests to it would follow MP4, by a decision of its own.

## 9. Departures from the frozen proposal, and additions

| Frozen text | This design | Reason |
|---|---|---|
| "Exchange two ghost layers and reconstructed traces" | Two ghost layers are exchanged. The owner recomputes the neighbour's trace and mark from them. | One exchange fewer per evaluation. The fluxes and voltages still have one writer. The row `seam.trace` compares the two. PA-05 offers the literal reading. |
| "normalized field differences within 10⁻¹⁰" | The design aims at equal bits | Stricter, never weaker. The gate is the owner's (PA-07). |
| "fixed global summation order or compensated deterministic tree" | The tree: each piece, then the pieces in order | Follows the text. The serial order is kept for one piece. |
| "Cartesian process grid over physical indices" | Followed; the default grid is radial slabs | Section 4.2 |
| "Restore using global indices, independent of the writer layout" | Followed; the record format is unchanged | Section 4.9 |
| C5, the `partition` field | A second accepted value | The field exists for this. |
| P8 depends on "P7 and separate authority" | P7 is not closed (stage B is not qualified) | Any step before that needs the owner's exception (PA-01). |
| "fixed global summation order or compensated deterministic tree" | As built, both: the global order for the inventories, the tree for what is booked in every step | A record must restore into any layout, and `Restore` compares the inventories bit for bit (Section 4.7). |
| Not in the frozen text | `LocalTransport`: all pieces in one process | Tests without MPI; the base of the OpenMP plan |
| Not in the frozen text | Every process holds the ledgers, and processes without a piece are allowed | A caller such as the SEP model gives the number of processes and may ask any of them (Section 12.2). |
| Not in the frozen text | The error of a failed stage equals the serial one | The rejection history is part of the restart record. |

## 10. Limits and risks

- **A large change of a solver whose physics is still open.** Stage B has five failing rows and a stopped wall test. Step MP1 touches the file that those rows exercise. Its check is that nothing changes, row by row; until that check passes, the step is not done.
- **The serial output path** bounds the gain of cap runs (Section 6). The first version accepts that.
- **Ledger digits depend on the layout.** A record's own digest therefore differs between layouts; its field digest does not.
- **Same executable, same processor type.** Rule 3 is claimed only then.
- **Periodic boundaries across a cut** are refused in the first version. As built, each direction is treated by itself: a mesh that is periodic in angle can be cut in radius, and the reverse.
- **The root needs memory for the global arrays** at an output: about 43.5 MB per cut on 1,024×256, plus the gathered work arrays. As built, it needs them at every ledger as well, and at the start.
- **Formal results stay serial.** A decomposed run is development evidence until the owner decides otherwise (PA-13).

## 11. Decisions asked of the owner

**Decided on 28 December 2026: the owner accepted all fourteen recommendations** ("i accept your recommendations"; DECISIONS item 65). The table is kept as it was asked.

| ID | Question | Recommendation |
|---|---|---|
| PA-01 | May development of parallel operation start before P7 is closed? | Yes, as a development-order exception for steps MP0 to MP3. It qualifies nothing, and the makefile keeps refusing `AMHD_MPI=1` until step MP3. |
| PA-02 | What is made parallel | The two-dimensional solver only (Section 4.1) |
| PA-03 | The process grid | General `pr × ptheta`, radial slabs by default; radial seams first (MP2a), angular seams second (MP2b) |
| PA-04 | Ownership of shared faces and edges | One writer, as the frozen proposal says (Sections 4.3 and 4.4) |
| PA-05 | The neighbour's trace and mark at a seam face | Recomputed by the owner from the two ghost layers, with a row that compares. The alternative is to send them, the literal reading, at one more exchange per evaluation. |
| PA-06 | The ledger sums | Partial sums per piece, added in the order of the pieces (Section 4.7). Serial digits unchanged; decomposed digits differ in the last places. |
| PA-07 | The gate for the fields of a decomposed run | Equal bit for bit. The frozen proposal allows 10⁻¹⁰. |
| PA-08 | Outputs and restart | The root gathers and writes with today's writers; formats unchanged; a second value of `partition` (Section 4.9) |
| PA-09 | The structure: phases, pieces, the `Transport` interface, and `LocalTransport` | Yes (Section 4.10) |
| PA-10 | The interface and the build | An optional layout argument; `amhd_mpi` as a separate library; the communicator given by the caller and duplicated; `MPI_THREAD_FUNNELED` (Sections 4.11 and 4.12) |
| PA-11 | The verification rows | A new experimental group `parallel`. Its list and gates are written into an inventory and approved before any output (Section 5). |
| PA-12 | Periodic boundaries across a cut | Refused in the first version |
| PA-13 | The standing of decomposed runs | Development evidence. Formal runs stay serial until step MP5. |
| PA-14 | OpenMP | The plan of Section 7: measure, then pieces on threads, then the output path; loops inside a piece only on evidence. Nothing of it before step MP3. |

## 12. The goal: the solver advanced inside the SEP simulation

Added in draft 1.1. The owner stated the goal on 28 December 2026: "the goal is to run the code as a part of the SEP model,where the mhd model is advanced during and as a oart of the SEP simulation" (DECISIONS item 65). This section says what that changes in the design above. It asks no new decision, and it orders no link to the SEP model: term 6 of DECISIONS item 20 stands, and the link has its own proposal (`SEP_SHOCK_LINK_PROPOSAL_v1.md`), which needs a new draft for this goal.

### 12.1 What a run looks like

- The SEP run is an MPI program. Before a particle step to time t, the SEP model calls the solver's collective `AdvanceTo` on its processes, and then reads the front.
- The particle processes wait while the MHD advances. The MHD time is therefore added to the wall time of the SEP run in full, on every process. That is the reason to make the solver parallel, and it sets the measure of success: the wall time of one MHD step on the processes of a SEP run. On one core the 1,024×256 mesh needs 20.5 minutes per simulated hour at the start of the drive (Section 2.8).
- The coupling is one way: the particles do not act on the MHD. The solver may therefore run ahead of the particles by any margin.

### 12.2 What it changes in this design

| Part of the design | Under this goal |
|---|---|
| Number of processes (Section 4.2) | Given by the SEP run, not chosen for the MHD. The solver must accept any number, and use a part of the processes when there are more than the mesh can be cut into (a piece needs four cells across a cut). |
| Communicator (Section 4.11) | Unchanged: the caller gives it. The SEP model would give `MPI_GLOBAL_COMMUNICATOR` or a part of it. |
| Outputs (Section 4.9) | The archive is no longer the way the result leaves the solver. What the particles need at each particle step comes from memory: the location, the normal and the speed of the front, later the states on both sides. The archive and the restart record stay, at their own, rarer times. |
| The root's work at an output (Section 6) | It splits in two. The part the particles need (primitives, the tracker) is paid at every particle step: 0.03 s on 1,024×256, against 0.62 s for one MHD step on one core. The part that writes files, 1.1 s a cut, is paid rarely (Section 2.8). |
| Shape of the pieces (PA-03) | The tracker searches along radial columns. A piece that holds whole columns, an angular cut, can search its own cells; what joins neighbouring columns, the ridges and a fit over six columns to each side, works on a few numbers per column. Radial slabs cut every column, so the search would need the fields gathered or the candidates merged. This speaks for angular cuts in a coupled run. Step MP0 found no difference in cost between the two shapes: a wedge costs the same per cell as a slab, alone and four side by side (Section 2.8). |
| The front on every process | Every particle process needs the front. It is a few numbers per column, so it is sent to all processes after each advance. |
| Restart | A restart of the SEP run needs the MHD restart record and the tracker's history beside the particle state. The record is written by the root (Section 4.9) and does not depend on the layout. |
| Verification (Section 5) | Unchanged. A coupled run adds its own checks, which belong to the link. |

### 12.3 What a parallel solver does not settle

The link proposal gave five reasons for advancing the solver once, before the particles (its Section 3.3). A parallel solver removes the third, that a serial solver holds every process at every step. Two others remain, and they belong to the design of the link:

- **The particle side's front wants the whole coronal history when it is created.** A history that grows during the run needs a new, forward-only kind of front there.
- **The tracker fits the speed of the front over outputs up to 180 s later.** A particle step to time t then needs the MHD at t + 180 s. Because the coupling is one way, the solver can simply be kept that far ahead.

One more option follows from the one-way coupling and is noted, not proposed: the MHD could run on a few processes of its own, ahead of the particles, while the other processes move particles. Whether the particle model can leave processes without particles is a question for the link.
