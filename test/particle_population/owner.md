# Isolated AMPS owner lists and geometry

This development fixture tests the [owner transaction](../../src/pic/particle_population/README.md#from-owner-lists-to-a-candidate-plan)
with live AMPS storage. It stops before the solver advances.
The two supported entry modes are `Shadow` and `IsolatedCommit`. Production
Task 8 has no adaptive hook to either mode.

## Reproduce

Start from two clean AMPS build trees with the normal SHARE dependency.
In each private tree change only `RequestedParticleBufferLength=200000` to
`RequestedParticleBufferLength=17` in `input/test/gc-coupled-amr-norm.input`.
Use `mode=off` for MPI and `mode=on` for MPI with OpenMP.

```sh
./Config.pl -application=test/gc-coupled-amr-norm -openmp="$mode" -spice-path=nospice -spice-kernels=nospice
make -j6 amps
```

From the source checkout, pass absolute binary paths and a fresh output directory.

```sh
python3 test/particle_population/run_population_owner.py "$mpi_amps" "$out" --hybrid "$hybrid_amps"
g++ -std=c++17 -O3 -Wall -Wextra -Werror -Isrc/pic/particle_population \
  test/particle_population/population_geometry_test.cpp src/pic/particle_population/population_geometry.cpp \
  -o "$out/geometry"
"$out/geometry"
```

The runner launches `--population-owner` at 1 and 4 ranks with one worker
in the MPI build and one and two workers in the hybrid build. It saves each
log, launch command, thread settings, binary checksum and parsed receipt
in the case directory or aggregate `result.json`. Omitting the hybrid binary
leaves its four rows SKIPPED. A missing or malformed receipt is an error.

## Fixture and expected results

The bounded NORM cube has 4 cells per block edge, 7 coarse blocks and 8
fine blocks. The 960 physical leaf cells include empty cells. The cold
samples occupy one coarse and one fine cell on different owners at four
ranks. The two other ranks participate with empty lists. All motion and
weight data use solver units. The mixer uses seed 8054 and physical cell
keys. Layout or slot order cannot change this fixture's analytic answers.

* At each site one marker has an identical new arrival in a recycled slot.
  Both have velocity (0.25,0,0), base 2.5 and correction 0.5. The arrival
  remains in the inventory but is excluded from selection. The shared
  spatial split at base count 8 moves the two daughters by ±0.05 cell
  widths about the old position and sets each correction to 0.25.
* On the next step both arrivals become eligible. The shared AMPS local
  triplet merge at base count 1 returns the cold triplet to two markers,
  each with correction 0.5. Across both sites the selected species has
  4 → 6 → 4 records and represented weight 5 throughout. Every filler
  belongs to the other species and retains represented weight 1.75.
* The coarse owner is filled to exactly sufficient and one-short capacity.
  A separate inverse edit tests temporary demand and the reuse of a
  previously released slot. This scheduling control supplies no merge
  physics evidence. In the two-worker run the main worker's free list
  is empty at admission. The serial list-inserting allocator must find
  the other worker's available capacity.
* Across 28 transaction calls per layout the fixture checks agreement,
  completed claims, mesh and owner epochs, duplicate pushes, stale arrival
  and edit keys, invalid weights and counts, one marker leaving its cell,
  an exhausted plan budget, corrupt list links, exceptions and signed
  allocator bounds. Rejections must have the expected category. Snapshots
  compare full particle bytes, list heads, free pools, allocation counts
  and process generator state after rejection, shadow and no-op.

The separate geometry test uses half-coarse-cell integer coordinates.
The imposed-field oracle compares the line invariants z and dy·x − dx·y
with their closed-box extrema. It checks each cell, both field directions,
face and corner tangencies, the edge and corner collar and the sphere
distance tests. The imposed-only downstream and combined clear counts
are 288 and 608 for C16, and 31,732 and 105,674 for C64.

## Interpretation and limits

For the separate `--population-policy` comparison use the normal
200,000-slot deck, without the 17-slot modification above.
Run `bash test/particle_population/run_selected.sh "$amps" "$out"`
with a fresh output directory. It checks the AMPS triplet,
fast, charge and charge-diagonal decks on one and four MPI ranks.
The initial isolated list has 64 ions, one protected ion arrival and
64 electrons on each of two sites. Only the coarse ions are eligible.
The fixture compares a read-only plan against an isolated commit, then
reads back the packed particle bytes. At the coarse site it integrates
each trilinear corner charge for both constrained methods and the three
raw diagonal velocity moments for charge-diagonal. Each change must be
at most $2\times10^{-13}$ of the sum of the two nonnegative values.
The two layouts must have identical method, draw and removal receipts.
The independent [exact reference](charge_merge_oracle.md) covers the
case where a local corner expands onto several independent AMR nodes.

The controller requires a rank-independent logical mesh epoch and the
rank's frozen AMPS mesh revision. AMPS updates that counter during local
block operations, so identical global geometry can have different local
counters. The supplied arrival keys and completion flags are fixture
inputs. The adapter for actual boundary delivery, the signed contact
and field support maps, and the numerical next-response checks remain
separate work. All bodies are refused by this transaction. The geometry
calculations alone cannot authorize an electron sweep.

The owner saves the current rank's buffer bytes for exact stale-state
detection during planning and frees that copy before application. Peak
scratch grows with the local buffer size, cell count and retained edit
operands. No production memory or timing claim follows from the 17-slot
tests. No validation datasets or observations enter these checks.
