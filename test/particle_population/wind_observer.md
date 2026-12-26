# Read-only particle replay on the lunar AMR wind

This is the Phase 2 development recorder for the standalone full-orbit [lunar application](../../srcMoonPlasma/README.md). It supplies the [field response](response.md), [population statistics](ensemble.md) and [charge replay](charge_replay.md) tests. It also runs with the absorber removed. It performs no particle selection, merging, splitting or relocation.

## Running the comparison

Build the standard MPI-only lunar application in a configured AMPS checkout with SHARE available. The executable reads the solver choice at run time. Set `prior` to the unchanged binary from the same machine, build flags and physical fixture. Omit the last argument to test observer versus ordinary execution within just the current build. The latter comparison alone cannot detect a change common to both paths.

```sh
make test_moon-plasma-native_compile TESTCOMPILEJOBS=10
t=test/particle_population
out=$(mktemp -d "$PWD/test_output/gc_pic/observer.XXXXXXXX")
/usr/bin/python3 -B "$t/test_wind_observer.py"
for g in wind sphere; do
  for s in native nodal; do
    where="$out/$s-$g"
    /usr/bin/python3 -B "$t/run_wind_observer.py" "$PWD/amps" "$where" "$s" "$g" \
      --steps 3 --ranks 4 --seed 8054 --old-binary "$prior"
    /usr/bin/python3 -B "$t/audit_wind_observer.py" "$where/observer" > "$where/audit.json"
  done
done
```

The launcher uses the ordinary [nightly input](../../input/test/moon-plasma-nightly.in) and its solver transformation. Only the short duration, output cadence, chosen seed and requested body condition change. In the observed arm add the following assignment inside the existing `#begin lunar_wind: setup` block.

```ini
population_observer_steps = 3
```

The default 0 disables recording. A positive integer N through `steps` records launch plus the first N pushes. `--steps 3 --record 2` exercises the transition back to unobserved stepping. Keep `particle_population = none`, both charge corrections disabled, one MPI thread and trajectory absorption for the sphere. The smoke cases use the production bounded relative current and level-local magnetic reconstruction. No altered state is fed back to either solver.

Each comparison writes three separate case directories when a prior executable is supplied. Keep each complete directory with its command, deck, binary fingerprint, output, exit status and file hashes. The runner requires the same non-observer CSV and TSV products, field solver receipts, particle count and absorption receipts byte for byte on the same layout. Compare different ranks and different solvers by declared numerical metrics separately.

## Recording clock and ownership

[RecordPopulation](../srcGCUniformOscillation/bounded_wind_comparison.h) walks only the final owner lists. State 0 is the completed launch. Each state k follows the push, outflow and loss bookkeeping, all-face reservoir delivery, MPI exchange and weight conversion and precedes a possible population operation at Task 8. Solve k uses state k−1. A cached native preparation for the next push must preserve this distinction.

The [recorder](../../srcMoonPlasma/population_observer.h) creates marker IDs independent of particle slots. It enumerates disjoint sequences starting at rank + 1, in strides of the process count. Local slot reuse after deletion gets a new ID. On migration both [packing and receiving](../../src/pic/pic_parallel.cpp) observe the actual order per peer. Counts and IDs travel separately via MPI all-to-all and variable-count all-to-all. A rank may have zero outgoing and incoming records. It must still participate. A missing, duplicated or unretired ID invalidates the record. The ID belongs to this run and decomposition.

Particle sorting after MPI exchange hashes the non-link bytes of each AMPS particle. An extra field for an otherwise inert ID changes the sort order and subsequently floating-point sums. Keeping IDs in a separate array preserves the particle signature and record length. Reserve eight bytes per configured particle slot per rank while recording, plus per-push exchange buffers. The two binary tables alone use 88 bytes per live marker per snapshot, about 44 MiB across ranks for 524,288 markers. Budget for field, cell, event and diagnostic files in addition. Use a short observation window before a longer campaign.

## Reading the records

Files start with `population_` and end with a schema version, rank and, for snapshots, generation. The binary marker format is little-endian IEEE binary64. Each 80-byte record contains three position doubles, three velocity doubles, the positive effective weight, two unsigned 64-bit integers for slot and local cell, and two unsigned 32-bit integers for species and arrival. Read the matching unsigned 64-bit ID sequence in exactly the same order. Map each local cell using the matching rank and generation.

| Record | Interpretation |
|---|---|
| `config` | Clock, physical scales, resolved species IDs, seed, patch and method. Output index 0 is electron and 1 is proton regardless of the generated PIC species order. |
| `cells` | Lower corner, width, current B, actual species base weights, retained charge density and action, body, protection and imposed/local line masks. Covered parents are absent. |
| `particles`, `ids` | Final owner records. Arrival marks a reservoir insertion during this push. A migrating resident keeps its identity. |
| `transport` | Real face crossings and trajectory contacts. A reservoir marker crossing a second face immediately has two events sharing one ID and no resident slot. Fraction is relative to the full simulation step. |
| `contact` | Each positive centre-CIC tap with its signed integrated charge recorded inside the real insulating store. |
| `balance` | Counts, weights, arrivals and mesh revision by rank, push and species. |
| `trace`, `nodes`, `vertices`, `current`, `response` | Constrained corner traces, independent masters and replay witnesses for the [actual solver inputs](response.md). |

The solver cube spans [0,4]³ with its centre at (2,2,2). Multiply centred positions by `length_m`, velocities by `speed_m_s` and B by `B_T` for SI. Read the physical clock from `step_s`. Marker weight is the block base times its individual correction. The face table's `represented_number` column contains solver weight. Multiply only once by `marker_weight_unit` for the physical particle count and then by the signed elementary charge for coulombs. A physical contact removes exactly that mobile charge and adds the same signed amount to the insulator.

The [independent audit](audit_wind_observer.py) verifies integer leaf tiling, line intersections with a closed buffered patch, cell ownership and trajectories. The post-kick velocity transports each surviving particle for a complete step. For an impact or exit use only the path to contact, and for an arrival only the remaining fraction. The field source has a separate midpoint clock. The protection check uses the full support of masters shared with sphere cells and the receiving centres of actual impacts. The preliminary exclusion expands each leaf by two coarse spacings per axis. These checks confer no permission to merge near the surface or to edit electrons.

Verify counts exactly and check each species' physical balance against initial inventory plus gross throughput with relative tolerance 2e−13. Also check signed face charge, momentum and kinetic energy, the complete speed histogram to 1e−12, area-integrated fluence to 2e−13 and the retained charge distribution. The auditor reports migration on both ranks. It computes the effective sample count as (Σw)²/Σw² and divides the total represented number by total exterior volume, including empty selected cells. The local temperature is the number-weighted mean of within-cell temperatures. The pooled temperature adds the variance of cell mean velocities about the regional mean. Upstream speed follows the nightly convention −uₓ. Unavailable or empty regions carry no thermal estimate.

The short C16 histories exercise these paths on four ranks. C32, C64 and uniform U32 tiling checks are algebraic. No long-run baseline, production memory benefit, external-code agreement or observational validation is inferred.
