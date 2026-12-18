# Orbiter projected area

The Orbiter drag coefficient uses the area of the spacecraft silhouette
perpendicular to the mesh-frame relative gas velocity. Project every surface
triangle and take the area of their planar union. A single sight line through
several facets contributes once. When a projected triangle is edge-on, its
area is zero. AMPS uses

\[
q=\frac{1}{2}\rho |\mathbf U|^2,\qquad
F_D=\mathbf F\cdot\hat{\mathbf U},\qquad
C_D=\frac{F_D}{qA_{\rm proj}}.
\]

Changing the reference area changes the reported \(C_D\), its uncertainty,
and diagnostics divided by projected area. It leaves the force and the
effective drag area \(F_D/q\) unchanged at fixed physical inputs.

## Input and compatibility

The historical point-marking algorithm remains the default at 2,000 pixels
per axis. Its map and numerical output preserve existing input and regression
references. The new method is selected through a common schema 2 projection
block. The block applies to every wall and epoch in that input.

```text
#begin projection
  method = pixel_center
  pixels = 4000
  write_map = false
#end projection
```

The corrected default is 4,000 pixels per axis when `pixels` is omitted.
Use an integer grid size from 16 through 8,192 for a sensitivity study. The
optional map uses the same flag and grid-center format as the legacy map.
Disable it for multi-epoch campaigns unless the map is needed for inspection.
A 4,000-square map has 16 million text rows. The bit mask uses 2 MB per MPI
rank at that resolution.

## Algorithm

The legacy method samples each projected triangle at many points and marks
any cell reached by those points as an entire contributing pixel. This can
expand the silhouette by counting partially covered boundary cells. At the
top and right grid limits, integer pixel addresses can also move beyond the
intended row. The new method evaluates occupancy at each pixel center.

1. Build an orthonormal basis perpendicular to the velocity using Orbiter's
   axis convention. Subtract one common mesh node as the projection origin
   before taking dot products. This reduces loss of precision for a translated
   mesh. All MPI ranks use the same mesh and grid bounds.
2. Divide the projected bounding box into an `N × N` grid. Each of the
   `N²` pixels has area \(\Delta x\Delta y\). Each rank takes its assigned
   triangles and marks only centers within each projected triangle.
3. For each row of centers intercepted by a triangle, intersect the row with
   its edges. The minimum and maximum crossings give the occupied horizontal
   span because a triangle is convex. Include centers between the endpoints.
   The ordered edge interpolation gives the same shared-edge crossing for
   both incident triangles. The grid clips each axis before converting to a
   linear bit address. Edge-on triangles are discarded.
4. Reduce the local bit masks to rank zero with bitwise OR. The union then
   counts each pixel once. Broadcast the area to all ranks. A zero or
   nonfinite area is rejected because drag normalization would be undefined.

The PIC-independent projection plane and scanline raster are in
[ProjectionRaster.h](ProjectionRaster.h). The production MPI integration and
optional map writer are in [Orbiter.cpp](Orbiter.cpp). The kernel needs
C++17 and the standard library. The independent verification script uses
Python, NumPy and the GEOS C library.

## Verification

The analytic fixtures test a flat square at normal and oblique incidence,
mesh translation, velocity scaling and reversal, overlapping faces,
shared edges, pixels on the edge of the grid, edge-on faces, invalid inputs,
and the bitwise union of separately rasterized sets. Odd grid dimensions
exercise row boundaries that fall inside a byte.

The GOCE comparison uses the same 300-triangle BDF mesh and all 50 audited
two-orbit inflow directions. It compares the production raster kernel against
an independent GEOS planar polygon union. The prior 2,000-pixel legacy
results are retained as the baseline. Errors are
\(100(A_{\rm raster}/A_{\rm GEOS}-1)\). The acceptance limit for the corrected
default is a maximum absolute error of 0.1% on these 50 directions.

| Method | Pixels per axis | RMS error | Maximum absolute error |
|---|---:|---:|---:|
| Pixel center | 250 | 0.31968% | 0.77015% |
| Pixel center | 500 | 0.21799% | 0.53237% |
| Pixel center | 1,000 | 0.11369% | 0.35714% |
| Pixel center | 2,000 | 0.03786% | 0.11201% |
| Pixel center | 4,000 | 0.01761% | 0.06084% |
| Pixel center | 8,000 | 0.00874% | 0.02411% |

The legacy raster overestimates the GEOS area by 0.30637–0.63857% on the
50 directions. The corrected 2,000-pixel grid misses the 0.1% limit, so
the corrected default uses 4,000. Individual directions can have
nonmonotone error under refinement as centers move relative to the
silhouette edge. The results qualify the default only on the tested mesh
and directions. Thin projected features on other geometries may need
additional refinement.

Run these commands from the AMPS root to compile and verify the kernel.

```bash
out=$(mktemp -d "$PWD/test_output/srcOrbiter/goce-projection-XXXXXXXX")
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror \
  srcOrbiter/test/test_projection_raster.cpp -o "$out/test_projection_raster"
/usr/bin/python3 -B srcOrbiter/test/goce_projection_convergence.py \
  "$out/test_projection_raster" input/goce-flight/goce.bdf \
  test_output/srcOrbiter/goce-drag-area-decomposition-20261217/drag-area.csv \
  "$out/convergence"
```

The driver records the tested mesh, executable and archive table hashes
in `summary.json` and writes each of the 300 grid-direction comparisons
to `projection-convergence.csv`. The archive table can be reproduced with
[the decomposition tool](tool/goce_drag_area_decomposition.py).
