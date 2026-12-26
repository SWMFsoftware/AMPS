# Phase-space kernel replay

The replay drives the same `PIC::ParticlePopulation::Plan` and phase-space
kernels used by AMPS. It covers charged one-cell operations in Cartesian
normalized units. Physical charge sign selects the species. The represented
particle number passed to AMPS is the reference coefficient multiplied by
that sign. The fixture uses a unit block weight and identical velocity units
in both planners. The separate normalization control changes only the
reference-velocity multiplier.

## Inputs and checks

The input is the one-rank trace of the 1,028 isolated production reference calls
frozen in PC0. Its SHA-256 is
`3b179d740451ad45f4e1a9565f3c0e0efa3be5850bc176e5b3f8696e57d2d9bf`.
The PC0 evidence packet is stored separately from the source tree.
Its `run_manifest.json` records build provenance, signed weights, raw state,
fixture coverage and reference version. The example below uses the original
packet directory. No observations are required.

The replay tests discrete selection and numerical state separately.

- Replay the exact stored doubles and all recorded draws in order. In the
  heavy and count stages the draw key uses the Morton pair ordinal and,
  within that pair, longitude followed by polar cosine. The merge window
  uses group zero and the three Cartesian axes. Fast permutation group
  keys are one plus the flattened velocity bin, followed by the retry and
  descending-swap ordinal. Exhausted, extra and out-of-order draws are errors.
- Compare candidate order, Morton membership and order, component clip masks,
  shifted merge grids, overlapping bin membership, ordered merge groups,
  acceptance and refrozen particle lineage after each pass. The comparison
  distinguishes bin-order inversions in a relative `1e-9` location/velocity
  tie from selection changes. Verify the magnitude of the recorded output
  differences separately.
- Evaluate an independent 80-digit spatial and velocity reconstruction and a
  dense solve of the unscaled original merge equations. For the fast case
  evaluate the optimum from the augmented system. Require state deviations
  within `1e-11` of cell width, peak input speed and input represented number.
  Test the five scalar moments at the original `2e-13` gross-relative gate,
  including exact agreement on zero scale. Evaluate centered energy about
  one pre-operation center. Use the propagated half-ULP floor only for the
  dedicated cold velocity controls, where the relative check is
  storage-limited. Record comparator and AMPS failures separately.
- Replay the same bank with AMPS keyed draws, seed 61224 and the cycle from
  the case header. This measures native-stream activity and numerical
  accuracy independently of reference draw order.
- Record changes in the first spatial moment and in the eight unconstrained
  trilinear cell loads, normalized by input represented weight and, for
  the first moment, cell width. The actual AMPS field deposit, charge receipt
  and next-response checks belong to the owner integration tests.
- Run five focused analytic controls for the small-speed branch, explicit
  velocity normalization and weight correction, a position inset below
  coordinate resolution, weight-correction underflow and an unused draw.

## Run

From the active checkout with Python 3.11 or later and a C++17 compiler:

```bash
out=test_output/gc_pic/phase-space-replay
mkdir -p "$out"
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    -Isrc/pic/particle_population test/particle_population/phase_space_replay.cpp \
    src/pic/particle_population/population_{dispatch,phase_space,weights,amps}.cpp \
    -o "$out"/phase_space_replay > "$out"/build.log 2>&1
"$out"/phase_space_replay controls > "$out"/controls.log 2>&1
python3 test/particle_population/phase_space_replay.py \
    test_output/gc_pic/particle-population-phase0-external.olRDbRb1/runs-distributed/trace-1/raw.0.csv \
    "$out"/phase_space_replay "$out"/cases \
    --trace-sha256 3b179d740451ad45f4e1a9565f3c0e0efa3be5850bc176e5b3f8696e57d2d9bf
```

Read `cases/result.json` for the per-method counts, maxima, comparator
breaches and explained ties. The two streams retain their independent
draw counts, ordered selector diagnostics and AMPS before/after evidence
in `cases.in`, `reference.out` and `own.out`. A matched refusal stays a
refusal. The test returns failure when an exercised replay or independent
numerical criterion fails. Full owner, solver and intervention parity
requires the separate linked campaigns.
