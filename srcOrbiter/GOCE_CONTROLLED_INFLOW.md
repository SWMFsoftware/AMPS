# Controlled GOCE inflow sensitivity

The F2 experiment measures the separate force responses to mesh-frame
relative-flow direction, relative speed and neutral gas temperature.
It uses the existing collisionless DRIA configuration, including the
400 K wall and energy accommodation of 0.82. These are prescribed
surface settings. Each AMPS run solves a steady synthetic inflow
assembled from the archived GOCE states. The experiment measures
numerical sensitivity over the selected arc.

## Selection before simulation

Split the ordered 50-epoch two-orbit arc into two 25-state halves.
Choose epochs 013 and 038, the existing quarter- and three-quarter-arc
pilot states, as the two fixed reference states. In each half, select
the archived state with the largest angle between mesh-frame flow unit
vectors, the largest absolute difference in relative speed, and the
largest absolute difference in neutral temperature. Resolve equal
distances by choosing the earlier archived epoch. The selection uses
only the prescribed inflow. A new job starts with the reference state
and changes the selected input. The joint job applies all three changes.
Its inputs can come from different archived epochs.

| Reference | Direction substitution | Speed substitution | Temperature substitution |
|---|---|---|---|
| 013 | 021, 2.192° | 008, +17.237 m/s | 025, +95.892 K |
| 038 | 046, 2.838° | 033, +18.122 m/s | 049, +108.826 K |

The references cover both chronological halves of the archive. Effect
sizes are finite differences for these prescribed perturbations. The
sample does not determine a continuous response surface over the orbit.
Atmospheric composition stays fixed at each reference. Its independent
sensitivity is covered by the F1 species reweighting study.

## Implementation and numerical controls

The driver validates the original M3 campaign receipt, all 50 inflow
hashes, the compiled species table and mesh. It reaudits both archived
baseline runs against the production drag and force-component output.
All eight new jobs use the exact archived M3 executable. This keeps the
particle weighting, mover, mesh, sampling schedule and surface kernel
fixed for each comparison. The driver preserves the reference species
number densities, wall settings, mesh-frame inertial flight direction,
spacecraft mass and characteristic time-step speed in the AMPS cases.

Write `u = speed × direction` for the mesh-frame relative gas velocity.
A direction substitution changes the orientation of `u` at fixed
speed. A speed substitution scales `u` at fixed direction. A
temperature substitution keeps the full reference velocity unchanged.
The implementation starts from the archived schema 1 case and replaces
only the velocity, temperature, run seed and case label.

Separate six-rank seed blocks start at 2014300000. The preparation
command takes seed ledgers for the other campaigns and refuses any
overlap. The launch uses one OpenMP thread per rank and two independent
groups of six physical cores. It dispatches the same perturbation at
each reference first, beginning with direction. The run driver verifies
the complete seven-window sampling history and reports only audited
1000-iteration final windows. A job that fails the audit retains its
native output for inspection.

## Reported quantities and limitations

Effective drag area is `F · û / (ρ |u|² / 2)`, with `û` aligned
with the gas velocity relative to the spacecraft. The normalization
changes with the prescribed speed in the speed and joint jobs.
The force divided by dynamic pressure is independent of the projected
area estimator, which is used for the drag coefficient.
Along-track deceleration is `−F · t̂ / mass`, with the reference
unit vector `t̂` held fixed. This keeps geometric projection changes
from being conflated with new orbital states.

Every contrast is the new run minus its independently seeded archived
baseline. The uncertainty combines the two native impact-based variance
estimates. The three single-factor contrasts share one baseline, so
their errors are correlated through that term. The difference between
the joint contrast and the sum of the three single-factor contrasts is
`joint − direction − speed − temperature + 2 × baseline`. Its
conditional variance therefore includes four times the baseline variance.
The uncertainty model assumes independent impacts and distinct seeds.
Repeated impacts and the limited number of independent replications
can affect its accuracy. An inconclusive contrast indicates the
resolution of these runs.

## Reproduction

The files below are the local campaign archive and controls. Run the
first command from the AMPS checkout with the existing M3 archive.
Choose a fresh output directory. Reusing the same seed block reproduces
the campaign. For independent repeats, choose a new block and include
the earlier campaign among the seed reservations.

```bash
data=test_output/srcOrbiter
output="$data/goce-f2-reproduction"
driver=srcOrbiter/tool/goce_controlled_inflow.py
/usr/bin/python3 -B "$driver" prepare "$data/goce-gsi-m3-20261217" "$output" \
    --seed-ledger "$data/goce-gsi-d2-20261217-DxeUAnz5/campaign/campaign.json" \
    --seed-ledger "$data/goce-gsi-m2-seeds-20261217/campaign.json" \
    --seed-ledger "$data/goce-drag-inflow-pilot-20261217-J4NV7gl7/run/pilot.json" \
    --seed-ledger "$data/goce-stage1-n1-9IMfCTD4/pilot.json" \
    --seed-ledger "$data/goce-stage1-p2-oxygen-build-V1C0wXqL/endpoint-smoke/plan.json" \
    --seed-ledger "$data/goce-stage1-p2-oxygen-build-V1C0wXqL/endpoint-smoke-200/plan.json"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg \
    taskset --cpu-list 0-11 /usr/bin/python3 -B "$driver" run "$output" --jobs 2
/usr/bin/python3 -B "$driver" report "$output"
```

The launcher wraps the existing archived GOCE run and audit driver
under `studies/spacecraft_drag/flight`. Reuse the prepared directory to
audit successful jobs and continue after a failed attempt. If the
launcher stops, verify the reported failure before relaunching. The
driver retains prior attempts. Do not run simultaneous launch commands
for one campaign. The output directory contains the input hashes and
rank seeds in `design.json`, the native force histories, per-run
audited metrics and the current comparison in `results.json`. The
report command can also record partial progress. The accompanying
`comparison.csv` gives effective-area contrasts and signed along-track
acceleration changes. After all eight audits, the report writes
`controlled-inflow-contrast.pdf` and `controlled-inflow-contrast.png`.
The error bars show one conditional sampling standard deviation.

## Completed experiment

All eight runs completed and passed the final-window audit at
11:00:12 CST on 18 December 2026. The two lanes took 22 minutes
44 seconds on the recorded host. Individual runtimes were
306.5–363.0 seconds. The final samples had 288,215–296,309
wall impacts per run. A separate Decimal readback reproduced
the effective-area and signed acceleration contrasts and their
conditional standard deviations from the native force records.
The raster area agreed with the native area for the selected
direction target within 2 × 10⁻¹⁶ m² in all eight runs.

| Substitution | Reference 013 area change, m² | Reference 038 area change, m² | Reference 013 signed acceleration change, µm/s² | Reference 038 signed acceleration change, µm/s² |
|---|---:|---:|---:|---:|
| Direction | −0.17337 ± 0.02157 | −0.14437 ± 0.02200 | +0.52322 ± 0.06235 | +0.43197 ± 0.06201 |
| Speed | −0.01482 ± 0.02193 | +0.01234 ± 0.02235 | −0.00735 ± 0.06357 | −0.08668 ± 0.06320 |
| Temperature | +0.08930 ± 0.02212 | +0.10711 ± 0.02255 | −0.25857 ± 0.06400 | −0.30222 ± 0.06362 |
| Joint | −0.07051 ± 0.02178 | −0.06179 ± 0.02216 | +0.17758 ± 0.06308 | +0.14787 ± 0.06261 |

Direction gave the largest absolute area response for the prescribed
changes at both references. Raising the neutral temperature increased
the area. The area changes from the small speed increases each lie
within one estimated standard deviation of zero. The joint change
minus the sum of the individual changes is +0.02838 ± 0.04370 m²
and −0.03687 ± 0.04453 m² at the two references, so these samples
leave the interaction unresolved.

[Comparison plot](../test_output/srcOrbiter/goce-f2-controlled-inflow-20261218-C4JVlkWL/run/controlled-inflow-contrast.pdf)
· [Numerical table](../test_output/srcOrbiter/goce-f2-controlled-inflow-20261218-C4JVlkWL/run/comparison.csv)
· [Independent native readback](../test_output/srcOrbiter/goce-f2-controlled-inflow-20261218-C4JVlkWL/independent-readback.log).
