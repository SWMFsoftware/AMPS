# Tests of the solver on several pieces and processes: the rows and their gates

**Proposal for the owner's decision · Draft 1.1 · 30 December 2026**

**Status: written as the first part of step MP4 of `PARALLELIZATION_PROPOSAL_v1.md` (DECISIONS item 82), and corrected after an independent review. No test program, no table entry and no inventory of it exists yet. No row has been run.**

- Decision PA-11 asks for this list: "A new experimental group `parallel`. Its list and gates are written into an inventory and approved before any output." The rows follow Section 5 of the parallelization proposal, called "Section 5" below. What departs from it is listed in Section 7.
- "§11" and "§17" are sections of the frozen proposal, `AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md`.
- The tests use no observations and no event data. They compare the solver with itself in one piece, which the groups `general`, `meridian` and `solar` judge.

## 1. The short answer

- **Two groups, 138 rows.** `parallel` has 66 rows and needs no MPI: all pieces live in one process. `parallel-mpi` has 72 rows and runs the same solver on 1, 2, 3 and 4 processes, and `amhd-run` on 4.
- **The main gate is equality.** A cut mesh must give the bits of the mesh in one piece. For 100 rows the measured value is a count of what differs or is wrong, and the gate is zero.
- **The other gates:** 32 rows have the limits of §11 for ledgers and magnetic flux. Six rows plant a defect and pass when it is detected. No gate is derived from an output.
- **A test that cannot fail is the main risk.** Three things guard against it: every case must prove that it exercised what it is named for (Section 3), six rows are controls with a planted defect, and the defects of step MP3 are planted once more against the new tests (Section 8).
- **Most outcomes are known in advance.** The development checks of steps MP2b and MP3 compared most of the same quantities and found no difference. Section 6 says what is new.
- **You decide seven points** (Section 9). After that the inventories are fixed and the programs are written.

## 2. Rules for every row

1. **The reference** is the solver in one piece, without a layout and without a process group, in the same test program. It is made afresh in every test.
2. **Equal** means equal bit for bit, the bits of zeros and of values that are not numbers included.
3. **The measured value** of an equality row is the number of values that differ, over all its grids, orders and steps. The gate is 0. The row also reports how many values were compared, and it names the first difference: grid, step, array and index.
4. **A row with several limits** reports the largest ratio of a value to its own limit. The gate is then 1.
5. **A comparison of nothing is no PASS.** A row whose test compared no value, or whose case did not meet its witness (Section 3), has the status ERROR.
6. **The mesh must really be cut.** The test checks the number and the sizes of the pieces, not only the layout that the solver reports. Otherwise ERROR. The rows on one process are the exception: they compare a group of one process, without a cut, with no group.
7. **Statuses** are those of the library: PASS and FAIL when the criterion was evaluated, ERROR for a failure of the test itself, SKIP for a missing capability. The receipt accepts only PASS for these rows.
8. **On several processes** every process compares what it holds, and the numbers of all are added. The root writes the row. When a process stops or waits forever, the test ends by its time limit, its rows are missing, and the receipt fails.
9. **Nothing is random.** Cases with irregular data use a fixed seed. Only the wall times of the speed rows change from run to run.

## 3. The cases

Every case runs at first and at second order, except `loop` (second order). The face solver is `hlld`. The transfers of the last step are recorded in every case. `cap`, `columns` and `pair` use the equilibrium-preserving mode.

| Case | What it is | Mesh | Steps | Witness, in the run in one piece |
|---|---|---|---|---|
| `constant` | Constant state with an oblique field, on a slab; open boundaries on four sides, and periodic ones across the direction that is not cut | 31×17 | 12 | None. The case can only show that a cut adds nothing. |
| `shock` | A strong, curved shock front that starts at the middle of the slab; two tags; the shock-front switch | 33×20 | 16 | Marked cells and switched faces |
| `rough_slab` | Every cell has its own state, pressures over six decades, on a slab | 34×18 | 25, or until the solver refuses | Rejected attempts and two-wave fallbacks |
| `rough_shell` | The same on a full shell with both poles, outer radius 30 times the inner | 29×18 | 25, or until the solver refuses | Rejected attempts, two-wave fallbacks and dropped slopes |
| `torsional` | Torsional wave on a full shell with both poles | 30×18 | 12 | Toroidal field in the cells at both poles |
| `ring` | Magnetic ring on a full shell, without subtraction of the equilibrium | 32×20 | 12 | Poloidal flux that changes at a radial seam |
| `loop` | Flux loop carried by a frozen fluid | 29×17 | 12 | Poloidal flux that changes at a radial seam |
| `pulse` | Pulse in the quiet wind, equilibrium-preserving mode; one tag, the boundary audit, a fixed sector of 4 columns | 32×17, hemisphere | 12 | Audit entries |
| `cap` | Localized drive on the wind, full transport; one tag, the shock-front switch, the audit, a sector of 5 columns | 32×16, hemisphere | 40 | Marked cells and audit entries |
| `columns` | The same in column mode | 32×16, hemisphere | 40 | Marked cells |
| `pair` | `cap` and `columns` advanced in lockstep | 32×16, hemisphere | 40 | The two arms differ from each other |

- "Witness" means: at least one, in at least one of the two orders. The counts are written into the rows.
- **The witnesses were checked before this draft,** on the solver in one piece only (30 December 2026; `tools/witness.cpp` and `draft/witness.txt` in the evidence directory). All of them occur. For `pair` the two arms were run one after the other, not in lockstep.
- **Grids in one process:** 2×1, 3×1, 4×1, 1×2, 1×3, 1×4, 2×2, 3×3, and the finest grid the mesh allows (parts of four or five cells). A direction with periodic boundaries is not cut (PA-12).
- **Grids on N processes:** all grids with at most N pieces. So runs with fewer pieces than processes are among them.
- The mesh sizes are mostly no multiples of the numbers of parts, so the parts are uneven.

## 4. The group `parallel`: 66 rows

"S5" marks a row that Section 5 names, "+" an added one.

### 4.1 Pieces and equality

| Rows | What is judged | Gate | |
|---|---|---|---|
| `window.geometry` | Every measure of a mesh (volumes, areas, lengths, centroids, lever arms, face coordinates) read through the window of a piece, for all grids and four meshes, the ghost cells included where the mesh has them | 0 differ from the mesh's own numbers | S5 |
| `layout.ownership` | Every cell, face and edge has exactly one owner. The owner is found a second time by the rule of the frozen proposal: the piece of the incident cell with the lowest index. Grids from 1×1 to the finest, sizes from 4 to 41. | 0 wrong, 0 without an owner, 0 with two | S5 |
| `layout.one_piece` | A solver with a layout of 1×1 against one without a layout: the whole restart record as bytes, digits of the ledgers included; `constant`, `torsional`, `cap` | 0 bytes differ | + |
| `layout.refusals` | A layout for another mesh, parts of fewer than four cells, no part at all, and a cut across a periodic direction are refused with the documented code, and no solver results | 0 not refused | + |
| `fields.identical.<case>`, 11 rows | After every step: all cell integrals, tags and face fluxes, the clock and the number of steps. At the start and the end also the primitives, the rates, face fluxes and voltages of the operator, and the face transfers of the last step. | 0 differ | S5 |
| `masks.identical.<case>`, 11 rows | Marked cells, switched faces, fallback flags, branches and analytic limits of every face, at the start, in the middle and at the end | 0 differ | S5 |
| `counters.identical.<case>`, 11 rows | Every counter after every step, the text of the last rejection included | 0 differ | S5 |
| `bookkeeping.identical` | All cases, after every step: the report of the boundary audit without its member `aggregate`, the integral of the heating, the imbalance of the magnetic flux, and the transfers through a side of the mesh that belongs to one piece | 0 differ | + |
| `options.global_index` | `constant` and `shock` with the options that name an index: a two-wave face forced on a seam, beside it and inside a piece; a list of marked cells on both sides of a radial and of an angular seam. Fields, masks and counters. | 0 differ | + |

### 4.2 Ledgers

Limits: 1e-10 of the summed absolute operands (§11). A line whose scale is zero must have the residual zero.

| Rows | What is judged | |
|---|---|---|
| `ledger.closure.<case>`, 10 rows (without `loop`) | The largest residual over scale of any line of the effective ledger, the raw ledger and the sector ledger, at the end, over all grids | S5 |
| `bookkeeping.side_totals` | All cases: the transfers through each side of the mesh, which are accumulated apart from the ledger. Their sum over the four sides against the boundary term of the ledger, and each side against the run in one piece, over the scale of the ledger's line | + |
| `restart.ledger_closure` | The lines of `ledger.closure` and `bookkeeping.side_totals` at the end of every run of `restart.layout_change` (§11: "Repeat across restart and MPI partition changes") | + |
| `ledger.difference.<case>` | The largest difference of a ledger term from the one in one piece, over its scale. No gate: DIAGNOSTIC (PA-06) | S5 |

### 4.3 Seams

| Rows | What is judged | Gate | |
|---|---|---|---|
| `seam.copies` | For `cap`, `rough_shell` and `torsional`, at every seam: the flux of the five fluid quantities, the tag fluxes, the induction flux, the magnetic flux and the edge voltages as the two pieces hold them, and both against one piece | 0 differ | S5 |
| `seam.trace` | The same cases: what a piece computes itself beyond its seam against the numbers of the piece there. These are the slopes of the first layer of ghost cells, and the marks of the first cells beyond an outer and an upper seam, without the corner cell, which no face needs. Also the ghost cells that it receives, and the two-wave flag of every edge against one piece | 0 differ | S5 |
| `seam.flux_ct.stokes` | An arbitrary smooth flux function on a shell with both poles. The flux of every face at a seam against the difference of the flux function at its ends; and the rate of change of every such face, in both pieces, against the voltages of the owner at its ends. The test forms the signs. | ≤ 1e-13 of the summed absolute operands (§11) | + |
| `seam.flux_ct.initial` | `torsional`, `ring`, `loop`, `cap`: signed over unsigned sum of the face fluxes of every cell at a seam, both poles included, at the start; the sums are formed by the test | ≤ 1e-13 (§11) | S5 |
| `seam.flux_ct.drift` | The same cells after every step: the change of the signed sum over the local scale of §11 (DECISIONS item 26); and the signed sum over the largest unsigned sum of the mesh | ≤ 1e-12 and ≤ 1e-10 (§11) | S5 |

**Whose copy of a seam flux enters a sum.** A piece takes all four fluxes of a cell from the voltages that it holds. With its own copies the sum is zero whatever the voltages are, and the test could not fail. So the flux of a seam face is always the owner's. In one process the gathered arrays of the solver already have it.

### 4.4 Rejections, failures, restart

| Rows | What is judged | Gate | |
|---|---|---|---|
| `rejection.global` | `cap` and `pair` with the stage hook, which rejects the first attempt, or the first two, in each of three steps; `cap` with a Courant number of 0.49, where single cells refuse; `rough_slab`. Fields, counters and the text of the rejection. Witness: at least one rejection that came from a cell, and one from the hook | 0 differ | S5 |
| `error.identity` | Failures planted in two pieces at once: in the initial state, the inflow state and the boundary voltage; and a step that no halving saves. Code, operation, index, stage, step and text; then the state that is left | 0 differ | S5 |
| `restart.layout_change` | `torsional`, `pulse`, `cap`: written halfway by one grid and continued by another, for 1×1 to 2×2, 2×2 to 1×1, 3×1 to 1×3 and 3×3 to 2×1; also `cap` with a Courant number of 0.49, written right after a step with rejected attempts. State, counters and the values of `bookkeeping.identical` at the end against the uninterrupted run in one piece | 0 differ | S5 |
| `restart.payload` | The same through restart bundles on disk. The word for the partition is read back as it was written, and a bundle with an unknown word is refused. | 0 differ, 0 wrong words, 0 not refused | + |

### 4.5 Cuts through the pole, the driver and the shock

| Rows | What is judged | Gate | |
|---|---|---|---|
| `partition.pole` | `torsional` and `rough_shell` on 1×4 and 2×4, whose polar pieces have four or five columns; the radial cuts meet the axis | 0 differ, as `fields.identical` | S5 |
| `partition.driver_seam` | `cap` on 1×2 and 1×4 with the end of the drive inside a piece, exactly on a seam, and half a column to either side of one | 0 differ | S5 |
| `partition.shock_seam` | `shock` on 2×1, 1×2 and 2×2, `cap` on 4×1, 1×3 and 1×4: the front stands on a radial seam and crosses an angular one. Witness: marked cells on both sides of a seam on every one of these grids | 0 differ | S5 |

### 4.6 Fault controls

The case is `cap` at second order, and the defect is planted in step 20, when the disturbance has passed the seams. A row passes when the named row's quantity breaks its gate with the defect and keeps it without the defect, in the same test (§11: "Each must trip its named invariant").

| Rows | The planted defect | Must trip | |
|---|---|---|---|
| `fault.ghost_wrong_neighbour` | Grid 4×1. The second piece gets the ghost rows of its two neighbours exchanged. | `fields.identical` | S5 |
| `fault.face_copy` | Grid 2×1. The copy of the energy flux of one seam face, the largest one, is changed by a relative 1e-9 in the piece beyond. | `seam.copies` | S5 |
| `fault.voltage_not_sent` | Grid 2×1. The voltages on the seam do not arrive; the piece beyond has zeros in their place. | `seam.flux_ct.drift` | S5 |

## 5. The group `parallel-mpi`: 72 rows

It exists only in a build with `AMHD_MPI=1`. In the names below, N is the number of processes, 1, 2, 3 or 4. One row takes all cases of Section 3 together.

### 5.1 On 1, 2, 3 and 4 processes

| Rows | What is judged | Gate | |
|---|---|---|---|
| `mpi.npN.group` | Every operation of `ProcessGroup` by itself: messages of no byte, one byte and 1 MiB, also cut into parts; the smallest number; a copy from every process to all; the first failure of a set of processes; the comparison of a number. Also with messages of the application under way on its own communicator (PA-10), and for N > 1 with a group of a part of the processes | 0 wrong results | + |
| `mpi.npN.fields`, `.masks`, `.counters`, `.bookkeeping` | As in Section 4.1, on processes | 0 differ | S5, the last + |
| `mpi.npN.ledger_closure`, `.side_totals` | As in Section 4.2 | ≤ 1e-10 (§11) | S5, the last + |
| `mpi.npN.ledger_digits` | The ledgers against those of the same grid cut inside one process, and the bytes of the restart record | 0 differ | + |
| `mpi.npN.seam_copies` (N > 1) | The magnetic flux of the seam faces as the two processes hold it | 0 differ | S5 |
| `mpi.npN.flux_ct` | `seam.flux_ct.initial` and `.drift` for the cells of each process. The flux of a seam face is the owner's copy, which the test sends itself. On one process: all cells | ≤ 1e-13, 1e-12 and 1e-10 (§11) | S5 |
| `mpi.npN.rejection`, `.error` | As in Section 4.4. For N > 1 the failures lie on different processes, for N = 1 at two places of the one piece. Every process must return the same error. | 0 differ | S5 |
| `mpi.npN.arguments` (N > 1) | One process gives another mesh, option, start time, layout, target time or order of solvers. Every process refuses with the same code and text. What only the root receives is refused elsewhere, or empty, as documented. | 0 not refused, 0 texts differ | + |
| `mpi.npN.restart` | As `restart.layout_change`. Every grid with at most N pieces is continued by the next one in the list, the last by 1×1 | 0 differ | S5 |
| `mpi.npN.restart_closure` | As `restart.ledger_closure`, for the runs of `mpi.npN.restart` | ≤ 1e-10 (§11) | + |

An empty list of solvers, and a first solver that is missing or of another group, are no part of `mpi.npN.arguments`. The header documents that the other processes then wait.

### 5.2 On 4 processes

| Rows | What is judged | Gate | |
|---|---|---|---|
| `mpi.np4.partition.pole` | `torsional` and `rough_shell` on 1×4 (polar pieces of four or five columns) and 2×2 (nine columns, a radial cut that meets the axis) | 0 differ | S5 |
| `mpi.np4.partition.driver_seam`, `.shock_seam` | As in Section 4.5 (§17: "changing partition boundaries through the driver and shock") | 0 differ | S5 |
| `mpi.np4.seam_trace` | `seam.copies` and `seam.trace`, on processes | 0 differ | S5 |
| `mpi.np4.stokes` | `seam.flux_ct.stokes`, on processes | ≤ 1e-13 (§11) | + |
| `mpi.np4.fault.message_lost` | `cap`, second order, grid 2×2, step 20. The messages of one exchange arrive as zeros. Every exchange of the step with at least one byte in turn. | Each one trips the comparison of fields, or the solver refuses the step; nothing differs without the defect | + |
| `mpi.np4.fault.wrong_partner` | The same on 4×1. The second process takes the cell messages of its two neighbours for each other's. | As above | + |
| `mpi.np4.fault.agreement_misses_process` | The same on 2×2. The common time step leaves out the process with the smallest one. | The clock differs; nothing differs without the defect | + |

### 5.3 The program `amhd-run`

| Rows | What is judged | Gate | |
|---|---|---|---|
| `mpi.run.ring`, `mpi.run.cap` | `amhd-run` on 4 processes with `--grid 2x2`, `4x1` and `1x4` against `amhd-run` on one: exit status, tables, archives, restart bundles; for the cap with both arms. Exemptions below. | 0 differ | + |
| `mpi.run.restart` | Stopped on 4 processes, continued on 2 and on 1, against the uninterrupted run on one process. The same exemptions | 0 differ | + |
| `mpi.run.labels` | A run on several processes, and every continuation of a run on several pieces, one on a single process included, writes manifest version 4 with the partition `decomposed-whole-mesh` from the first cut on. A run on one process that continues no such run writes version 3 without the new keys. | 0 wrong | + |
| `mpi.run.refusals` | A planar deck, a grid with more pieces than processes, a grid that is no grid, a missing deck: the documented exit status, as `mpirun` returns it, one message, and no process that waits | 0 wrong | + |
| `mpi.run.failure` | A run that the solver refuses, and an output directory that cannot be written: the exit status and the message of the run on one process | 0 differ | + |
| `mpi.scaling.` | Steps per second of `cap` on 512×128 on 1, 2, 3 and 4 processes. The test runs alone. | None: DIAGNOSTIC | S5 |

**Exemptions of the rows `mpi.run.`** These entries differ by design. Each must still satisfy a condition, which counts as a difference when it is broken:

- *Ledger terms* in the tables and in the restart record: closure within 1e-10. For `ring` and `cap` also the digits of the library's solver, cut into the same grid inside the test. That proves that the program used the grid.
- *Digests of the program, of files and of records:* each equals the digest that the test computes from the bytes of the same directory.
- *Words on how the run was made* (`schema`, `scope`, `partition`, the keys `mpi_`, `restart_partition` and `resumed_from_partition`): as documented for the command line, judged by `mpi.run.labels`.
- *Wall time and memory:* free.

## 6. What is known in advance, and what is not

- **Known.** The checks of steps MP2b and MP3 (DECISIONS items 76 and 80) compared the fields, masks, counters, bookkeeping, ledgers, seams, failures and restarts of these cases, and `amhd-run`, and found no difference. The witnesses were met there too. At second order the counters of the solver say: 2,158 marked cells in `shock`; 33 rejected attempts and 1,371 fallbacks in `rough_slab`; 32 rejected attempts, 1,061 fallbacks and 81 dropped slopes in `rough_shell`; 1,171 marked cells in `cap`. Ledgers closed to 3.4e-16.
- **Why the gates are still sound.** Equality was decided on 28 December (PA-07), before any code for several pieces existed. The numbers of §11 are those of the frozen proposal.
- **New.** The six fault controls were not run in this form. The flux sums at the seams were not formed by a separate code, and the Stokes comparison was not made at seams. A lost message may turn out to change nothing. The row would then fail, and that would be a finding about the solver.
- **What the rows cannot show.** An error that the solver in one piece has as well; that is the task of the other groups. More than one machine, another MPI library, more than four processes, processes that run different programs.

## 7. Departures from Section 5 and §11

| Asked for | Here | Reason |
|---|---|---|
| One group `parallel` | Two groups, `parallel` and `parallel-mpi` | A receipt fails on a missing row. With one group the default build, the sanitizer build and the nightly build could never pass, because they have no MPI. |
| Case "the one-dimensional limits on the slab" | `shock`, which varies in both directions | A state that varies in one direction hides a wrong ghost cell across the other |
| Eight fixtures | Three more: `rough_slab`, `rough_shell`, `loop` | Without them no case has fallbacks, dropped slopes or rejections that come from a cell. `loop` has a changing flux in the cells at the seams. |
| `ledger.closure` for every case | Not for `loop` | Its fluid is frozen. Nothing is transferred, and the ledger closes by construction. |
| Row `seam.flux_ct` | Three rows | §11 has a gate for the start and others for the drift, and asks for the Stokes comparison at "rank seams" |
| §11: reverse orientation at rank seams | Not repeated | The rows `induction.` of the group `meridian` judge it on the whole mesh. The pieces do not use those functions with a reversed orientation. |
| §11: smooth boundary quadrature within 0.1%, repeated for partitions | Not repeated | The transfers are integrals of face fluxes that `fields.identical` compares bit for bit, and of side totals that have their own row |
| "a seam face solved by both pieces" as a planted defect | `fault.face_copy`: the two copies differ by a relative 1e-9 | Two solutions from the same numbers are equal. Solving a face twice changes one counter only, and `counters.identical` judges the counters. |
| Two-wave edges among the masks | Counted in `counters.identical`, compared edge by edge in `seam.trace` | The public interface returns their number, not their places |
| All families through MPI on 1 to 4 processes | `window.geometry`, `layout.` and `options.global_index` only in one process; the rows of Section 5.2 only on 4 processes | The first send no message of their own. For the others §17 asks for "one and four MPI ranks". |
| Nothing about `amhd-run` | Six rows `mpi.run.` | Step MP3 added the program's options, labels and files. No permanent test covers them. |

## 8. How the tests are built

- **New files:** `tests/test_parallel.cpp`, `tests/test_parallel_seams.cpp`, `tests/test_parallel_mpi.cpp`, `tests/test_parallel_run.cpp`, the cases in `tests/support/parallel_cases.hpp`, and the inventories `tests/expected/parallel.txt` and `tests/expected/parallel-mpi.txt`.
- **Changed files:** the makefile (the programs), `tests/test_table.txt` (the two groups), the runner `test/srcAxisymmetricMHD/main.cpp`, and the documents. **No source of the library, no existing test, row, gate or inventory changes.**
- **Looking inside.** The rows `seam.copies`, `seam.trace` and `seam.flux_ct.stokes`, the three fault rows of Section 4.6, `mpi.np4.seam_trace` and `mpi.np4.stokes` need arrays that the public interface does not return. Their program, `test_parallel_seams.cpp`, compiles the solver's source file into itself. It is built once without and once with MPI. It then tests the same source, but not the same object file as the library. All other rows use the public interface and the library.
- **Planted defects without a change of the solver.** The exchanges between pieces and the group of processes are interfaces. The tests put their own object between, which passes everything on and disturbs one message.
- **The runner gets one key and one variable.**
  - `processes N` in the entry of a test: the test counts as N of the `--jobs`. It starts when N are free; when N is larger than `--jobs`, it starts when nothing else runs, which is the rule of CTest. While it waits for free places, no test behind it in the table is started, so that it cannot be kept waiting.
  - `variable launcher mpirun`, so that `--set launcher=...` can name another program. The options in the table are those of Open MPI (`-np N --bind-to none`); without `--bind-to none` two tests at a time would share the same cores.
- **The checks that end the step:**
  1. Both receipts pass on the MPI build. `parallel` also passes on the default build and on the sanitizer build. The MPI programs run once under the sanitizers by hand.
  2. The tests of all other groups and tiers are listed as before, and the tier `nightly` gives the statuses of step MP3 with the changed runner.
  3. The 127 defects of step MP3 are planted again, and the two groups are run against each. Every defect that they do not find is explained in the record. A gap in a test program is closed. A gap in the list becomes a proposal to the owner; no row or gate is changed without that decision.
  4. A test that is stopped at its time limit leaves no process behind, five seconds after the stop.

## 9. Decisions asked of the owner

| ID | Question | Recommendation |
|---|---|---|
| PT-01 | One group or two? | Two: `parallel` in every build, `parallel-mpi` only with `AMHD_MPI=1` |
| PT-02 | The added rows and cases, marked "+" in Sections 4 and 5, and the departures in Section 7 | Accept them |
| PT-03 | May one test program compile the solver's source into itself, to look inside, with and without MPI? | Yes. The alternatives are to drop the rows named in Section 8, or to add a diagnostic call to the solver. |
| PT-04 | The gate for the ledgers: 1e-10 of §11, or the 1e-12 that part of the stage B rows and my development checks used? | 1e-10, as Section 5 says. The measured closure is written into every row. |
| PT-05 | The status of a case that did not exercise what it is named for | ERROR, so that the receipt fails |
| PT-06 | The runner's key `processes` and the variable `launcher` | As described in Section 8 |
| PT-07 | The standing of the two groups | Experimental. They have no vote in stage A or stage B and are in no tier. Whether the nightly runs them is a later decision. |

The drafts of the two inventories are in `test_output/axisymmetric_mhd/amhd-mp4.Q0TETdns/draft/`. DECISIONS item 82 records their SHA-256. With the approval they are copied to `tests/expected/`, before the first test program is written.
