# GOCE Phase 2 design and verification

Phase 2 extends the collisionless drag study in three independent areas.
The reference flight deck and wall settings remain usable for archived
comparisons. [Phase 1 results](STATUS.md#stage-1-convergence-oxygen-coverage-and-composition).

| Workstream | Implementation | Verification |
|---|---|---|
| Projected area | Optional pixel-center silhouette with one common grid and a bitwise MPI union | Analytical geometry fixtures, grid refinement against GEOS on 50 GOCE directions, and a linked check for unchanged particle forces |
| Facet materials | Explicit mesh digest and a table linking native triangle attributes to immutable scattering settings | Uniform and grouped force equivalence, mixed-wall dispatch, equivalence after renumbering and rejection of invalid configurations before injection |
| Controlled inflow | Independent direction, speed and temperature substitutions at two fixed orbital states, including each joint substitution | Matched input and executable hashes, independent seed blocks and audited force histories |

## Runtime integration

Schema 2 separates the numerical projection settings, physical wall
assignments and upstream state. The projection block is common to the run.
Each named wall carries either one uniform law or a complete list of facet
materials. A case still selects its own upstream state and base seed.
Projection affects the drag coefficient denominator. Material assignment
affects the outgoing velocity at the actual hit facet. Neither requires a
change to the mover or force accumulation.

The loader verifies the resolved input across ranks. Before particles are
injected, Orbiter checks the BDF digest and the coverage of all native
triangle attributes returned by the standard mesh reader. Output records identify the
selected projection and materials only when those options are used. No
program in the production build depends on GEOS. The analysis uses GEOS as
an independent area reference.

[Projection algorithm and resolution study](GOCE_PROJECTED_AREA.md)
· [Material configuration and dispatch](MATERIAL_BOUNDARIES.md)
· [Inflow selection, controls and reproduction](GOCE_CONTROLLED_INFLOW.md).

## Linked controls

The linked controls use three MPI ranks, a single thread per rank and the
first archived two-orbit inflow. They request 175 iterations to reach a
nonzero 200-iteration force window after the startup samples. The same rank
seed block is reused deliberately for invariant checks. Report those records
as same-seed replays.

- Compare the archived D3 binary with the current uniform path.
- Select the corrected default of 4,000 pixels per axis and verify every
  force vector, impact count and force covariance against the legacy raster.
  Recompute the drag coefficient with the new area.
- Compare homogeneous DRIA on the original PID 1 mesh with uniform DRIA.
  Group PIDs 83 and 17 under one DRIA material and compare with uniform
  DRIA at the same pixel-center resolution. Check that the recorded
  triangle count is 300 in both material cases.
- Assign DRIA and CLL to groups 17 and 83 respectively for the mixed
  control. Renumber every BDF element as `10000 + 3 × original ID` and
  exchange the two property IDs and their assignments. The physical
  groups, geometry, triangle order and force histories must be identical.
- Reject two invalid grid settings, duplicate or zero attributes, the
  earlier `facet_ids` syntax, stale mesh provenance, missing or unused
  tags and a two-group input with the original single-tag mesh.

Build a clean `goce-flight` executable with the [Orbiter build procedure](LOG.md).
Set the following executable paths to the retained D3 and current binaries.
The harness uses MPI and writes logs, exit codes, force records and input
hashes below a fresh directory.

```bash
parent=$(mktemp -d "$PWD/test_output/srcOrbiter/goce-phase2-replay-XXXXXXXX")
driver=srcOrbiter/test/goce_phase2_integration.py
/usr/bin/python3 -B "$driver" prepare "$parent/cases"
/usr/bin/python3 -B "$driver" launch "$parent/cases" legacy-reference "$d3_amps"
for case in uniform pixel-center homogeneous grouped mixed mixed-renumbered \
    invalid-pixels invalid-legacy-grid duplicate-id invalid-id legacy-facet-ids \
    bad-mesh-digest missing-attribute unknown-attribute untagged; do
    /usr/bin/python3 -B "$driver" launch "$parent/cases" "$case" "$phase2_amps" || exit
done
/usr/bin/python3 -B "$driver" verify "$parent/cases"
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p 'test_*.py'
make -C src/general/input test
```

The DRIA and CLL assignments in this harness are controlled software inputs.
An as-flown material study still needs the exposed coatings, dated surface
temperatures and applicable gas–material parameters. The controlled inflow
study uses prescribed archived atmospheric states and supports numerical
sensitivity claims within the tested conditions.

### Linked results

The clean build using the original mesh library passed seven positive controls and nine pre-injection
rejections. The uniform and homogeneous material runs reproduced the
archived D3 force and component histories with the same seed. Switching
from the legacy raster to the 4,000-pixel raster changed the epoch 001
silhouette from 1.13652456 to 1.13172349 m². The two calculations had
52,147 impacts and the same drag of 0.00779820061 N. The corrected linked
area matches the same raster evaluated on the mesh without MPI.

Both versions of the mixed-wall mesh gave 51,700 impacts and drag
0.00702862133 N, with identical force and component histories after
accounting for mesh and input provenance. The startup banner and force
receipt report the same verified mesh digest, attributes, triangle counts,
coefficients and temperature. All five corresponding archived Phase 2 runs
matched at all four windows, including the component histories and nodal
surface fields apart from the intentionally changed group IDs. The shared
input grammar passed seven tests. The Orbiter Python suite passed seven
mesh-tagging tests and eleven oxygen-coverage and Walker endpoint tests.
Six-rank input preflight verified all 300 existing schema 2 selections
and 1,800 rank seeds. Representative schema 1 and 2 receipts matched D3.

Local records from 18 December 2026 include the
[source digests](../test_output/srcOrbiter/goce-attribute-binding-20261218-9I8sI1jO/source.sha256),
[linked control results](../test_output/srcOrbiter/goce-attribute-binding-20261218-9I8sI1jO/cases/verification.json),
[execution log](../test_output/srcOrbiter/goce-attribute-binding-20261218-9I8sI1jO/linked.log)
and [comparison with the earlier EID implementation](../test_output/srcOrbiter/goce-attribute-binding-20261218-9I8sI1jO/archive-check.json).
