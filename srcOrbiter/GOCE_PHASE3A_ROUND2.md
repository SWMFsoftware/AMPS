# GOCE numerical invariance controls

## Fixed state and comparison

The experiment uses the GOCE two-orbit epoch 025, seven-species NRLMSIS
2.1 co-rotating inflow, a uniform 400 K wall, and the same convention-A
DRIA input at 0.82 as the longer burn-in campaign. Each job uses the
production force-free cut-surface mover, normal-drift flux and six
single-threaded MPI Mersenne Twister ranks. The reference particle count
is 31.25. This affordable count supports repeated control runs, with
uncertainty evaluated against the existing 0.2% precision goal.

Use eight independently seeded reference runs from the earlier longer
burn-in study and four new independent seeds per control. The one
short baseline replay uses the original seed and exact initialization
cache solely to qualify the instrumentation. Baseline force, component
and particle-stride records agree with the archive. The native reporting
checks account for injected, escaped, absorbed and remaining particles
by species. The reflected-history ledger also closes against first
reflections, reflected escapes and the remaining reflected particles.
Each evaluated integration requires positive reflected escapes,
consistent native force-hit accounting and zero mover removal errors.

| Control | Changed input | Matching requirement |
|---|---|---|
| Half time step | Double the time-step reference speed and halve reference injection count | Same mesh, flow, species weights and physical sampling times |
| Finer cut-cell AMR | Reduce the minimum permitted surface-refinement scale and recalibrate the time-step reference speed from the startup probe | Smaller cells at the same domain, production step, species weights and exposure |
| Planar tessellation with native AMR | Subdivide each input triangle into four children, with the production AMR regeneration unchanged | Same material, surface, domain, global step and weights. Different volume cell topology makes this a coupled sensitivity |
| Planar tessellation with fixed AMR | Subdivide the same input triangles and load only the baseline octree through the production stale-cut-face path | The same realized spatial cells, all new face descriptors rebound, and both normals and cell volumes initialized from the subdivided surface |

The matched windows begin after 2,574 reference moves and sample 3,000
reference moves. At the reference step of 3.4980080343713608 µs this is
9.003872680471883 ms of burn-in and 10.494024103114083 ms of exposure.
The coefficient test samples before moving. The isolated half-step
build therefore starts with 49 slots, then schedules doubled subsequent
windows so even that first exposure contains exactly twice the moves.
Its physical step is 1.7490040171856804 µs.

The subdivision creates 1,200 facets from 300 without moving the original
vertices. It shares a single midpoint node at every old edge, preserves
each material PID and uses the original orientation. At the precision
of the 16-column file format, the maximum midpoint coordinate rounding
is 1.46×10⁻¹⁶ m. The closed-mesh surface area and signed volume
are unchanged to the printed precision, 29.42878572124022 m² and
3.732559525880818 m³. This tests how the cut-cell geometry services
handle a different tessellation of the same piecewise planar body.
The operation introduces no new curvature or shape information.

The ordinary mesh cache contains a trailing cut-list format version
marker. The first fixed-volume probe stopped at its guard because the
archived marker was still present. The retry verifies the end-marker
layout and omits exactly the padded 200-byte cut-list version from a
private copy. The standard reader then consumes and discards the old
face list and binds descriptors to the new surface. The archive is
unchanged. The corrected probe bound all 1,200 current faces and its
volume-mesh listing was byte-identical to the baseline. Surface normals
and gas cell volumes were regenerated on those retained cells.
[Preserved initialization error](../test_output/srcOrbiter/goce-phase3a-round2-20261222/launch-fixed-surface.log)
· [Corrected probe](../test_output/srcOrbiter/goce-phase3a-round2-20261222/subdivided-fixed-amr-probe/result.json).

The native refinement probe changes 2,360 to 2,486 blocks in the
subdivision case. It changes the emitted volume mesh from 63,720 to
67,122 bricks. The finer AMR probe produces 5,552 blocks and halves the
reported minimum cell widths in each axis. An exact output digest tests
the unchanged volume grid where required. If a raw digest differs, the
audit compares sorted cell bounds after independently checking the
eight corners of every emitted Cartesian brick. The cell check uses
the precision of the native volume-mesh listing.

Compare independent-seed means, their combined standard errors, and
pointwise Welch 95% intervals in body-frame force and positive
deceleration opposite the inertial flight direction. Keep the
two-combined-SE screen. Its outcome and the numerical adequacy of the
confidence interval are distinct. A wide interval with a small
difference establishes limited sensitivity, with the uncertainty
reported explicitly.

## Round 2 comparison results

All four groups completed four runs each. Reopening all 16 native
records verified particle, reflected and force accounting and all
seven printed particle weights. Reported deceleration differences are
control minus the mean of the eight independent reference runs.

| Control | Difference ± SE (µm/s²) | Pointwise 95% interval (µm/s²) | Along-track interval half-width relative to baseline |
|---|---:|---:|---:|
| Half step | +0.05234 ± 0.03934 | [−0.05347, +0.15816] | 1.233% |
| Finer AMR | +0.03832 ± 0.03603 | [−0.05615, +0.13279] | 1.101% |
| Natural subdivision and AMR | +0.09499 ± 0.02565 | [+0.03480, +0.15518] | 0.701% |
| Subdivision with retained AMR | −0.01651 ± 0.03262 | [−0.09943, +0.06642] | 0.966% |

The half-step force comparisons all meet the two-SE screen. Finer AMR
meets it in force X and along-track acceleration. Body-axis force Y
changes by −3.398×10⁻⁵ N with SE 1.153×10⁻⁵ N, and Z by −1.722×10⁻⁵ N
with SE 0.690×10⁻⁵ N. Those two transverse component screens fail.
Natural tessellation with automatic AMR changes force X and the
along-track projection by more than two SE. All four runs with retained
AMR emitted the original volume mesh byte for byte and rebound all
1,200 current facets. All four force comparisons of this group meet
the two-SE screen. The intervals leave the 0.2% along-track invariance
target unresolved.
[Reaudited design and force tables](../test_output/srcOrbiter/goce-phase3a-round2-20261222/analysis-final/).

The final report also compares the two subdivided cases directly using
their independent seed groups. Both use the same 1,200-facet surface.
Natural minus retained AMR changes the volume-cell coordinates and
connectivity while the ambient state, wall, time step, burn-in,
exposure, weights and external domain are matched. The along-track
difference is +0.11149 µm/s² with SE 0.03421 µm/s² and a nominal
95% interval of [+0.02528, +0.19771] µm/s². This exploratory
comparison leaves the prespecified two-SE decisions against the
eight-run reference unchanged.

## Boundary distance

The original four-group campaign skipped the distance-only control.
[`BoundaryInjection.cpp`](BoundaryInjection.cpp) forms its injector
list from external mesh faces, and the
[`ForceFreeCutSurface` mover](../src/pic/pic_mover_force_free_cut_surface.cpp)
uses the computational box for its outer exit event. Changing the
current domain offsets moves injection and removal while changing the
realized spatial cells. The earlier larger-domain result retains this
combined meaning.

A follow-up implemented the distance-only control on the same volume
mesh using an interior source box. It keeps the outer removal boundary
because the collisionless trajectories that leave the inner convex box
cannot return to the spacecraft. The four independent runs passed the
source-rate and native force audits. Their along-track change is
−0.00425 µm/s² with SE 0.02578 µm/s². The pointwise 95% interval
half-width is 0.706% of the reference mean.
[Fixed-mesh interior source control](GOCE_INTERIOR_INJECTION.md).

## Reproduction

Use a fresh directory and the archived builds and inputs identified by
the input plan. Reserve distinct six-core groups when overlapping jobs.

```bash
base=test_output/srcOrbiter
run="$base/goce-phase3a-round2-replay"
tool=srcOrbiter/tool/goce_numerical_invariance.py
/usr/bin/python3 -B "$tool" prepare "$run"
for variant in baseline half-step fine-cut-cell; do
  taskset -c 0-5 /usr/bin/python3 -B "$tool" build "$run" "$variant"
done
taskset -c 0-5 /usr/bin/python3 -B "$tool" run "$run" baseline exact-replay
for variant in fine-cut-cell subdivided; do
  taskset -c 0-5 /usr/bin/python3 -B "$tool" run "$run" "$variant" probe
done
for variant in half-step fine-cut-cell subdivided; do
  for repeat in 1 2 3 4; do
    taskset -c 0-5 /usr/bin/python3 -B "$tool" run "$run" "$variant" "rep$repeat"
  done
done
/usr/bin/python3 -B "$tool" prepare-fixed "$run"
taskset -c 0-5 /usr/bin/python3 -B "$tool" build "$run" subdivided-fixed-amr
taskset -c 0-5 /usr/bin/python3 -B "$tool" run "$run" subdivided-fixed-amr probe
for repeat in 1 2 3 4; do
  taskset -c 0-5 /usr/bin/python3 -B "$tool" run "$run" subdivided-fixed-amr "rep$repeat"
done
/usr/bin/python3 -B "$tool" report "$run" "$run/analysis"
```

The local run directory preserves each frozen deck, rank allocation,
logged gas and wall settings, time-step scale, species weights and
force-record audits. MPI preflight requires local sockets. The native
builds use the audited corrected flux and Mersenne Twister executable
configuration with isolated additions to the sampling schedule,
resolution settings, mesh loader or diagnostic output specified above.
[Plans and native run receipts](../test_output/srcOrbiter/goce-phase3a-round2-20261222/).
