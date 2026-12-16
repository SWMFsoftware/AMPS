# Fixed-AMR charge relocation development tests

| Contract | Configuration and inputs | Oracle and acceptance |
|---|---|---|
| Direct reference replay | Pinned CPU reference, two fixed 2:1 levels, one or four ranks, one worker, prescribed distributed particle snapshots from the AMR inflow and dipolar-body decks. Use one or three relocation passes, with population policies off. | Build the independent AMPS C++ action from this directory. Compare source-split density, masked response, RHS and prescribed-potential displacement at relative \(10^{-11}\). Check the real residual norm on the mask against 0.01. Compare checkpoints byte for byte between audited and clean runs on the same layout. Run both missing-record and missing-adjacent-source controls. |
| Global fit on a fixed chart | Gaussian NORM, \(c=1\), cube of side 8 with coarse and fine widths 2 and 1. Centred and asymmetric internal patches, powers of two in leaf volumes, deterministic signed tensor loading. Apply a 100:1 density reduction across part of the refined region. | Compare tangent against an exact one-coordinate deposit difference using the production hanging Q1 shape. Verify coarse and fine span, weighted inner residual, cap disposition and independent nonlinear redeposition. Score direct, identity, diagonal and fine-to-coarse arms against the same 5% admission target. A zero box and an artificially capped inner solve must refuse. A manufactured scalar checks the weaker cap acceptance separately from the early stop. |
| Linked transaction | Build the same MPI-only NORM bounded fixture as [the B1 pulse](../P3_B1_LINKED_PULSE.md), with `AMPS_B1_PRESCRIBED_PULSE`, individual block-local weights and one or four ranks. Run `--fo-b1-relocation-routes`. | Route exact sub-cap positions across all six faces of the 2:1 patch in both directions. The starts and destinations have base weights 1 and 8. Check both local and remote routes, represented charge, velocities, owning bins and marker uniqueness. An added sphere intersects a selected chord and vetoes the entire batch before the same batch is tested without that obstruction. |

The replay builds the AMPS centre-charge view from the source coordinates,
per-box status and signed particle weights in the reference audit. It uses
saved potential samples for the shift comparison and independently applies
the response rows to the saved potential. This certifies the reference
solve from the original physical rows. The AMPS global fit uses a
different charge representation and has its own independent oracle.
All tests here are numerical. No observation packets are required.

Source units for the replay are the normalized length, represented charge
and Gaussian field/rate conventions of the pinned reference input.
Coordinates are Cartesian in the box frame. Cycle, pass, target level and
source level identify every record. Particle identifiers include species,
original rank and marker ID. Audit files keep the per-box halo flags
because the same coordinate can have different ownership or ghost
semantics in two boxes. Exact endpoints are compared modulo a declared
period at periodic seams. For the linked AMPS tests, all manufactured
positions and weights are in Gaussian NORM.

Build from the AMPS root with C++17. Eigen 3 headers are required for the
compact global fit, as for the linked B1 pulse.

```bash
c++ -std=c++17 -O2 -Wall -Wextra -pedantic -I src/pic \
  test/srcFastWave/p3_amr_reference/replay.cpp -o "$output/amps-level-replay"
c++ -std=c++17 -O2 -Wall -Wextra -pedantic -I src/pic -I src/utilities \
  test/srcFastWave/p3_amr_reference/fit_check.cpp -o "$output/amps-fit-check"
"$output/amps-fit-check"
```

Install the audit with `install_level_audit.py` in a private copy of the
archived reference build. The script verifies the known patched source
hashes first. Build with `make -C src EXE`. Run with
`P3_EXTERNAL_AUDIT=levels`, one CPU worker and a fresh run directory.
The tracked scorer takes the AMPS replay executable, reference run
directory, `--ranks`, `--passes` and optional `--pushes`. Run directly
with Python 3. The `--fault omit-adjacent` control must exit 1 and the
`--fault drop-level-record` control must exit 2 and identify the required
missing phase. These tests qualify arithmetic on the recorded states.

Store the private build identities, compiler/MPI versions, input files,
executables or hashes, all rank archives, checkpoint comparisons, solve
logs, scoring output and exact commands. A discrepancy with an evaluated
criterion is FAIL. A malformed or incomplete record is ERROR.
Live charge history, particle feedback, physical sphere response, and
any unsupported event class are SKIPPED until their predecessors and
fixtures exist.
