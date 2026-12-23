# GOCE fixed-mesh injection-distance control

The original volume-discretization campaign changed the entire domain
when it moved the injection boundary. This linked diagnostic isolates
the injection surface instead. It keeps the realized AMR grid, outer
escape surface, GOCE shape, gas properties, wall law, particle weights,
time step, burn-in and sampling exposure from the reference state.
The source takes the six faces of a concentric inner box at one eighth
and seven eighths of each outer coordinate span. Relative to the nominal
source this is an inward shift of approximately 1.327625 m, 0.506400 m
and 0.591500 m on each respective pair of mesh-frame axes.

## Geometric and physical contract

The three-dimensional straight-motion mover transports a gas molecule
with constant velocity between surface hits. The adapter requires gas
collisions, background interactions and extra open-flow injection to
be disabled. Every spacecraft vertex lies strictly inside the inner
convex box. Once a particle leaves the inner box with an outward
velocity, its coordinate along the crossed face normal continues away
from that face. The spacecraft is inside that enclosing plane, so
this particle cannot hit it or return to the inner box after that
exit. AMPS may keep transporting the particle in the outer shell until
it reaches the original deletion boundary. This does not change the
surface interaction of the interior trajectory. In steady homogeneous
collisionless inflow, transport along an unscattered ray preserves the
incoming reservoir phase-space density at the inner face. The empty
initial state and the shorter travel distance can change early windows,
which is why the primary estimates share the longer burn-in.

Native AMR leaf corners are converted to checked integer coordinates
of the same dyadic lattice. Each source face consists of whole faces
of blocks on its interior side. The startup audit rejects a straddling
leaf, verifies nonoverlap pairwise and requires exact integer area
coverage of all six rectangles. The projected source-face area is
(9/16) of its corresponding outer face for every direction. The same
species and reservoir velocities therefore give (9/16) of each
original face flux. This identity uses the actual face geometry and does
not depend on Poisson counts. The global particle weight is initialized
with the original outer-source rates before installing the interior
selector. Each species consequently has an expected (31.25\times
9/16=17.578125) model injections per global step across the inner box.

The isolated adapter reuses the production normal-flux function,
native block face frame, outward normal and face area, Poisson draw
loop, half-range velocity sampling and production mover. It selects
only the face masks. The native block-list dispatcher tests the current
MPI owner before every injection. The adapter also asserts current
ownership, block allocation, species weight and step at each active
call, and counts calls on tiles whose owner has changed. The audited
list spans the replicated AMR tree, so a partition change does not
duplicate an entry or remove it from the global list. Integrated Poisson
intensity, exact tile visits per step and realized draw counts are
checked separately, including agreement with the native species and
reflected-particle ledgers.

The usual GOCE geometry and initialization caches are copied from
the exact volume-control replay. The native volume-mesh listing must
match that replay byte for byte. The adapted selector and additions
are compiled in a private tree. The build audit checks the generated
changes against the archived baseline and tests every other generated
source for equality after normalizing preprocessing dates.

The first compiler guard used the generic AMPS OFF enum for the
open-flow selector, which has a distinct OFF constant. The guard
failed before a solver ran. The first retry exposed that the normal
working-tree cache kept the old include when the configuration
timestamp was unchanged. The successful regeneration retained the
corrected source guard and the frozen model and seeds. Both failed
build logs and the stale generated tree are preserved in the study
directory.

## Campaign and verification

The runtime state is the 025 snapshot with the same seven-species
co-rotating NRLMSIS 2.1 input, drag-calculation settings and uniform
convention-A DRIA wall at 400 K. The probe performs the startup and
source-accounting checks on six ranks before the four fresh independent
seeds. The original eight 025/N31.25 long-window baseline runs supply
the outer-source group. The primary pooled force estimates cover 3,000
moves after 2,574 moves of burn-in at 3.4980080343713608 µs per step.
The decision reports the independent differences and two combined
standard errors, with pointwise 95% Welch intervals. The same
statistical-resolution limits apply as in the other Round 2 controls.
This study does not score observations.

```bash
root=test_output/srcOrbiter/goce-interior-injection-replay
tool=srcOrbiter/tool/goce_interior_injection.py
/usr/bin/python3 -B "$tool" prepare "$root"
taskset -c 6-11 /usr/bin/python3 -B "$tool" build "$root"
taskset -c 6-11 /usr/bin/python3 -B "$tool" run "$root" probe
for replica in 1 2 3 4; do
  taskset -c 6-11 /usr/bin/python3 -B "$tool" run "$root" "rep$replica"
done
/usr/bin/python3 -B "$tool" report "$root" "$root/analysis"
```

Use a fresh output location and six available physical cores. The
archive records both the executed configuration and seed allocation.
The local Open MPI launcher requires access to its sockets.
[Run plan and native diagnostics](../test_output/srcOrbiter/goce-phase3a-interior-injection-20261222/).

## Results

The six-rank linked probe and all four fresh long runs passed. The
source consists of 360 unique AMR boundary blocks. The six face counts
in mesh-axis minus/plus order are 108, 84, 54, 54, 66 and 66. Every run
reproduced the original volume mesh bytes, time step, projection area
and seven printed species weights. All face/species rate and visit
identities and native particle, reflected-particle and force budgets
closed. The four long runs recorded 1.655–1.703 million active
face/species tile visits after a change from the initial owning rank.

| Observable | Inner minus outer | Combined standard error | Pointwise 95% Welch interval |
|---|---:|---:|---:|
| Body-axis X force (N) | +4.574×10⁻⁶ | 2.568×10⁻⁵ | [−5.569×10⁻⁵, +6.483×10⁻⁵] |
| Body-axis Y force (N) | −2.077×10⁻⁵ | 1.522×10⁻⁵ | [−6.218×10⁻⁵, +2.064×10⁻⁵] |
| Body-axis Z force (N) | −8.911×10⁻⁶ | 5.433×10⁻⁶ | [−2.104×10⁻⁵, +3.213×10⁻⁶] |
| Along-track deceleration (µm/s²) | −0.004252 | 0.025776 | [−0.064833, +0.056329] |

All four matched contrasts lie within two combined standard errors. The
inner-source deceleration mean is 8.578238 µm/s² and the outer reference
mean is 8.582490 µm/s². The along-track interval half-width is 0.706% of
the reference mean. The experiment leaves the 0.2% invariance target
unresolved. Earlier samples respond to the source placement. In the
50-slot window the mean hit count increased from 3.875 to 172.75. The
primary force estimates use the common later exposure and retain the
fixed-state scope.
[Reaudited force and source tables](../test_output/srcOrbiter/goce-phase3a-interior-injection-20261222/analysis-final/).
