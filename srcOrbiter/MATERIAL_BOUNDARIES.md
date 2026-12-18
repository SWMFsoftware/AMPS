# Surface materials in Orbiter

## What a triangle carries

Each NASTRAN triangle carries a group identifier in
`CutCell::cTriangleFace::attribute`. The [standard mesh reader](../src/meshAMR/meshAMRcutcell.cpp#L1500)
copies the CTRIA3 property ID (PID) into this field when the file-wide
`faceat` setting is omitted or set to `-1`. Orbiter uses the identifier to
look up a material in the selected schema 2 wall. A material contains a
wall temperature in kelvin, one scattering law and dimensionless
coefficients for each compiled gas species. All triangles with the same
PID share the material. Several PIDs can share a material.

The [GOCE BDF](../input/goce-flight/goce.bdf) has 300 distinct element
numbers (EIDs) and one PID, 1. Assign `attribute_ids = 1` for one material
on that file. For more groups, prepare a separate tagged copy from a
reviewed map. The earlier experimental `facet_ids` list selected EIDs.
To migrate it, give every EID in each group a PID in the derived file
and list those PIDs in the input. Simply renaming the key can give the
wrong assignment. Orbiter rejects the old key.

The properties of GOCE's exposed coatings remain unresolved. Neither the
source PID nor the groups in the numerical example supply evidence of
flight materials, measured temperatures or scattering coefficients.

## Run the two-material numerical control

Build `goce-flight` with `-model-data-path=.` as described in the
[run log](LOG.md). From the AMPS root, use a fresh directory for the
derived mesh and the outputs. The [control map](../input/test/goce-material-control.csv)
reproduces the alternating 150/150 DRIA and CLL split used in the earlier
element-based test. The [example deck](../input/test/goce-material-control.in)
specifies both materials, the first two-orbit inflow, three MPI ranks,
seed 2014500000 and the hash of the tagged mesh.

```bash
repo=$PWD
run=$(mktemp -d "$repo/test_output/srcOrbiter/goce-material-XXXXXXXX")
/usr/bin/python3 -B srcOrbiter/tool/tag_nastran_materials.py \
  input/goce-flight/goce.bdf input/test/goce-material-control.csv "$run/goce.bdf" \
  --source-sha256 9642fca85aee39f7c5b10aed8c24892b26950e1999a3d5a6bbb2713129bdf277 \
  > "$run/material-groups.json" || exit
cp input/test/goce-material-control.in "$run/phase2.in"
(cd "$run" && OMP_NUM_THREADS=1 mpiexec -n 3 "$repo/amps" \
  -i phase2.in -case two-orbits-001 -wall control)
```

The [tagging tool](tool/tag_nastran_materials.py) expects a CSV header
`element_id,attribute_id` and one row for every EID, in any order. Use
the SHA-256 of the geometry for which the map was reviewed. The tool
refuses an existing destination, duplicate, missing or unknown elements,
and invalid IDs. It handles the GOCE fixed-width, space-separated CTRIA3
subset in a single contiguous block. It changes only the eight PID columns
and checks the resulting token boundaries. Coordinates, units, EIDs,
connectivity, winding, order and line endings remain intact. This copy
is for AMPS surface calculations. The tool does not create engineering
property definitions for a structural solver.

For a mesh with surface injection, repeat `--protect-attribute N` for every
source tag to prevent any triangle entering or leaving its group. Orbiter
also checks that configured source tags exist. It cannot recover the
original membership of a retagged group from a runtime mesh alone.

Keep the original BDF, map and JSON receipt together. The receipt records
the source, CSV and derived BDF hashes and counts by tag. Copy its
`mesh_sha256` into each material wall that will use that derived BDF.

## Input contract

In a schema 2 `wall` replace the uniform `physics: gas_surface_interaction`
with one `physics: gas_surface_materials` block. This syntax example shows
two materials covering three groups. Replace the digest placeholder and
group IDs with those of the actual BDF.

```text
#begin wall: example
  seed_offset = 0
  #begin physics: gas_surface_materials
    mesh_sha256 = DIGEST_OF_LOADED_BDF
    #begin material: forward_control
      attribute_ids = 17, 21
      #begin physics: gas_surface_interaction
        model = diffuse
        wall_temperature_k = 400
      #end physics
    #end material
    #begin material: rear_control
      attribute_ids = 83
      #begin physics: gas_surface_interaction
        model = specular
        wall_temperature_k = 400
      #end physics
    #end material
  #end physics
#end wall
```

Separate positive PIDs by spaces or commas. Each distinct loaded PID must
occur exactly once. Supply an explicit wall temperature for every material.
For Maxwell specify `accommodation` for each species, for DRIA specify
`energy_accommodation`, and for CLL specify `normal_energy_accommodation`
and `tangential_momentum_accommodation`. Specular and diffuse require
no species coefficients. Uniform walls keep their existing law choices.

## Implementation and checks

1. [OrbiterRuntimeInput.cpp](OrbiterRuntimeInput.cpp) resolves the wall and
   case on every rank. The resolved digest covers the assignment and all
   physical parameters. Input-only `--check-input` and `--check-all` verify
   key names, digest syntax, ID lists, duplicates and coefficients without
   opening the mesh. [OrbiterMaterialInput.cpp](OrbiterMaterialInput.cpp)
   uses the existing surface validator and builds a sparse lookup from PID
   to material. It preserves the authored order of IDs for reporting.
2. [main.cpp](main.cpp) requires a single NASTRAN surface with no file-wide
   tag override, checks its SHA-256 and calls the ordinary mesh reader.
   `BindAttributes` scans the loaded triangles and checks coverage in both
   directions. It counts triangles per material before projection and
   particle injection. No original EID list, per-triangle lookup table
   or mesh-library change is needed.
3. At each contact `Reflect` looks up the native triangle's attribute and
   the incident species. It calls the existing kernels with explicit
   parameters in the face frame. The table stays read-only during
   transport. Subsequent contacts use the group of the new face.
   The common callback still samples momentum and energy from the
   velocities before and after each collision.
4. Startup, the text echo and native force records identify the verified
   mesh digest, scale to metres, each material's `attribute_ids`, actual
   `facet_count`, temperature, model and per-species parameters. The
   [linked regression](GOCE_PHASE2.md#linked-controls) checks them against
   the deck and an independent count from the BDF. The [offline tests](test/test_tag_nastran_materials.py)
   cover map integrity, injection protection, byte preservation and
   reproduction of the example inputs.
