# Common geometry for the controlled AMPS–SPARTA GOCE benchmark

The geometry export and native import checks passed. Both solvers recovered
all 300 oriented triangles at binary64 precision. This qualifies the
geometry input for a controlled spacecraft comparison. The spacecraft
force comparison remains pending. Matching the archived TU Delft
coefficients remains **SKIPPED** pending the original surface, input
conditions and simulation nodes. [TU Delft benchmark evidence](GOCE_SPARTA_REFERENCE.md).

## Geometry source and frame

The common input is the tracked GOCE flight BDF with SHA-256
`9642fca85aee39f7c5b10aed8c24892b26950e1999a3d5a6bbb2713129bdf277`.
It is the 300-facet Gmsh conversion of the engineering model released by
Monteiro et al. The original `goce.STL` has SHA-256
`5ab7df1cae7a5018babf7d965b765111a7aca9427482433bc311a216cf70d536`.
An independent read of the binary STL recovered the same multiset of 300
oriented triangle coordinate triplets after rounding the BDF coordinates
to the STL's binary32 storage precision. Cyclic shifts of triangle nodes
were allowed for this provenance check. Reversed winding was rejected.
The prepared solver files retain the BDF precision.
[Canonical BDF](../input/goce-flight/goce.bdf)
· [Authors' source model](https://github.com/MatildeM611/Aerodynamic-Models/blob/main/goce.STL)
· [Project geometry acquisition](../studies/spacecraft_drag/README.md#alternate-spacecraft-geometry-sources)
· [Earlier AMPS import verification](../test_output/srcOrbiter/20261206-goce-formats/import-comparison.json).

The BDF's extents are 5.31049990 × 2.02559996 × 2.36599994 in file units,
matching Fig. 2's 5310.5 × 2025.6 × 2366.0 mm. The shipped GOCE configuration
loads this file with a scale of 1 metre per BDF unit. The comparison frame
is the right-handed basic Cartesian frame of the BDF, with its original
origin and signed X/Y/Z axes. The BDF-to-SPARTA transform is exactly the
identity, including a zero translation. Conditions for a future
controlled comparison can be defined by signed velocity components in
these common mesh axes. Fig. 8 describes the paper's body frame. No
registration of the BDF origin or signed axes to ESA flight telemetry or
the TU Delft table was needed for this export.
[Monteiro et al., Figs. 2 and 8](https://amostech.com/TechnicalPapers/2025/Atmospherics_Space-Weather/Monteiro.pdf)
· [GOCE AMPS build configuration](../input/goce-flight.conf).

AMPS reads a byte copy of the tracked BDF. SPARTA receives its exact
decimal vertex coordinates and the same ordered triples. The export maps
the sparse BDF GRID identifiers to consecutive SPARTA indices in record
order. It uses the existing triangles without coordinate welding, geometry
repair, retriangulation, scaling, rotation or recentring. The only
CTRIA3 property ID is 1, which the AMPS reader preserves. The export
contains no wall collision rules or facet-to-material assignments.
[Geometry exporter](tool/prepare_goce_common_geometry.py).

## Verification and results

The independent geometry audit uses oriented edge incidence, vertex
links and signed volume to verify a closed outward manifold. For each pair
with overlapping axis-aligned bounding boxes, exact rational predicates
test triangle intersections against their shared indexed vertex or edge.
Run the predicates both on the original exact decimals and on the exact
rationals corresponding to numbers parsed as binary64. The silhouette
calculation takes the GEOS union of projected triangles. The diagonal is
the unit direction parallel to (1, 1, 1) in the common frame.

| Geometry check | Result |
|---|---:|
| Vertices / triangles / edges | 152 / 300 / 450 |
| Connected components / Euler characteristic | 1 / 2 |
| Edges with incidence two | 450 |
| Duplicate or unused vertices, degenerate or repeated triangles, inconsistent edges, nonmanifold vertex links | 0 |
| Bounding-box-overlap pairs tested / invalid intersections at each precision | 2,566 / 0 |
| Enclosed volume | 3.732559525880818 m³ |
| Total surface area / smallest facet area | 29.4287857212402 / 0.000164592376697 m² |
| Silhouette areas in X / Y / Z / diagonal | 0.821361105862 / 10.733828620251 / 5.305390400221 / 7.022601115591 m² |

The shell is concave. One vertex lies 4.4655 m on the exterior side of
another triangle's outward plane. A controlled spacecraft force run
must retain secondary impacts where the boundary permits them.
[Geometry measurements, transforms and hashes](../test_output/srcOrbiter/goce-common-geometry-20261223-THlNv76v/geometry-final/geometry.json).

| Native check | Acceptance rule | Observed result |
|---|---|---|
| AMPS NASTRAN input | Same binary64 coordinates, ordered connectivity and PID as source through the production reader and writer | 152 vertices, 300 triangles, all checks passed |
| SPARTA SI explicit-surface input | Same binary64 coordinates at all three ordered nodes of each triangle after native `read_surf` and `write_surf` | 300 triangles, all checks passed |
| SPARTA grid smoke | Every one of the 1,377 grid cells classified, zero cut cells with unmarked corners, and both reported gas volumes within 10⁻⁹ m³ of box volume minus exact shell volume | 1,248 outside, 9 inside, 120 cut. Maximum volume error 4.80 × 10⁻¹² m³ |
| Initialized Orbiter normals | All 300 outward unit normals agree within 10⁻¹² in every component with the normalized cross products of the ordered source facets | Maximum error 1.11 × 10⁻¹⁶ |

The table uses Python 3.11.14. A [repeat under Python 3.8.10](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/regenerated/geometry/native.json)
gave a maximum normal component error of 2.22 × 10⁻¹⁶. Both reads
used the same cache, coordinates and cross products. The difference
arose in the lengths computed with `math.hypot`. Recomputing each
Euclidean length from the binary64 cross product with 70 decimal
digits and rounding once to binary64 reproduced the Python 3.11
lengths on all 300 facets. Both versions satisfy the same criterion.

The SPARTA smoke used one serial process, a 17 × 9 × 9 grid, SI units,
and a box from (−4, −2.25, −2.25) to (4, 2.25, 2.25) m.
It runs surface mapping without gas, inflow or wall inputs. Its log
reports four tiny clipped edges removed during cell splitting. The
native readback preserved all 300 input triangles. The flow volume
comparison qualifies this smoke grid.
[SPARTA stdout](../test_output/srcOrbiter/goce-common-geometry-20261223-THlNv76v/sparta.log)
· [Pinned SPARTA clipping implementation](https://github.com/sparta/sparta/blob/d45cd118e48c77190e32be8163a63e692d91a3e0/src/cut3d.cpp#L977-L1009).

The AMPS probe directly calls the same `CutCell::ReadNastranSurfaceMeshLongFormat`
used by Orbiter. A fresh unmodified one-rank Orbiter executable also
started with the same prepared BDF. It reused the archived Phase 3A
`two-orbits-025` input and reduced the run's iteration cap to 1 to
exercise initialization and obtain the binary per-facet normals.
Any incidental force output was excluded from scoring.
[Native AMPS probe](test/goce_common_geometry_probe.cpp)
· [Orbiter startup log](../test_output/srcOrbiter/goce-common-geometry-20261223-THlNv76v/orbiter/amps-native.log)
· [Independent native verification](../test_output/srcOrbiter/goce-common-geometry-20261223-THlNv76v/native-final.json).

The export and native checks passed, along with all six new geometry
tests and six existing exact mesh tests. The tests reject open or inverted
surfaces, altered scale or winding, an unmarked grid corner, a wrong
exterior volume and incorrect initialized normals. The AMPS working
revision was `6ac1bb53154f3e0f03f36db6e18504cc51fa3baf`. The reused
Phase 3A Orbiter binary and libraries were built from
`0a706ff4adf4a423a2d8a5c476574ddf34a1bd58` with GCC 9.4.0, Open MPI
4.0.3 and OpenMP off. The mesh reader source was byte-identical in the
two trees. SPARTA was the CPU serial Release build of
`d45cd118e48c77190e32be8163a63e692d91a3e0` from the archived source
tarball with SHA-256
`08c2af312bc415cd9cf66e988b873843b778e32ae684de7fb8a8ec7e61133253`.
[New tests](../test_output/srcOrbiter/goce-common-geometry-20261223-THlNv76v/tests.log)
· [Mesh predicate tests](../test_output/srcOrbiter/goce-common-geometry-20261223-THlNv76v/shared-tests.log)
· [AMPS build receipt](../test_output/srcOrbiter/goce-phase3-integration-A-20261222/build.json)
· [Executed binaries and inputs](../test_output/srcOrbiter/goce-common-geometry-20261223-THlNv76v/run-sha256.txt).

## Reproduction

Run from the repository root with Python, NumPy and GEOS. The pinned STL
provenance check is optional. The solver geometry is reproducible directly
from the tracked BDF.

```bash
out=$(mktemp -d "$PWD/test_output/srcOrbiter/goce-common-geometry-XXXXXXXX")
py=studies/spacecraft_drag/.venv/bin/python
stl=/data/vtenishe/goce/raw/aerodynamics-geometry/goce.STL
"$py" -B srcOrbiter/tool/prepare_goce_common_geometry.py prepare "$out/geometry" \
  --source-stl "$stl"
"$py" -B -m unittest discover -s srcOrbiter/test -p test_prepare_goce_common_geometry.py -v
"$py" -B -m unittest discover -s srcOrbiter/test -p test_convert_goce_sparta_mesh.py -v
```

The native commands below use the existing campaign builds. The SPARTA
build can be regenerated using the pinned archive and serial CMake
configuration in the [controlled slab report](GOCE_SPARTA_CONTROL.md#reproduction).

```bash
prior=$PWD/test_output/srcOrbiter/goce-phase3-integration-A-20261222
build=$prior/production
sparta=$PWD/test_output/srcOrbiter/goce-phase3b-round3-CYX5pnzP/sparta-build/src/spa_
mpicxx -std=c++17 -O2 -isystem "$build/build/main" -isystem "$build/build/meshAMR" \
  -isystem "$build/build/general" -isystem "$build/build/pic" \
  -c srcOrbiter/test/goce_common_geometry_probe.cpp -o "$out/amps-geometry-probe.o"
mpifort "$out/amps-geometry-probe.o" \
  -Wl,--start-group "$build/build/libAMPS.a" "$build/share/lib/libSHARE.a" -Wl,--end-group \
  -lstdc++ -lstdc++fs -lmpi_cxx -o "$out/amps-geometry-probe"
"$out/amps-geometry-probe" "$out/geometry/goce.bdf" "$out/amps-readback.bdf" \
  > "$out/amps-probe.log" 2>&1
(cd "$out/geometry" && "$sparta" -in in.geometry > ../sparta.log 2>&1)

mkdir "$out/orbiter"
cp "$out/geometry/goce.bdf" "$out/orbiter/"
sed 's/^    iterations = 4575$/    iterations = 1/' "$prior/independent/flight.in" \
  > "$out/orbiter/startup.in"
(cd "$out/orbiter" && mpiexec -n 1 --bind-to none "$build/amps" \
  -i startup.in -case two-orbits-025 > amps-native.log 2>&1)

"$py" -B srcOrbiter/tool/prepare_goce_common_geometry.py verify "$out/geometry" \
  "$out/amps-readback.bdf" "$out/geometry/sparta-readback.surf" "$out/sparta.log" \
  --amps-normals "$out"/orbiter/amr.sig=*.TriangulationExternalNormalVector.bin \
  > "$out/native-readback.json"
```
