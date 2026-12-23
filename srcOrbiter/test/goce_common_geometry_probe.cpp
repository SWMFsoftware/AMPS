#include "meshAMRcutcell.h"

#include <cstdio>

// Exercise the same NASTRAN loader used by srcOrbiter at scale 1 m per
// BDF unit. The production writer exposes its in-memory coordinates and
// ordered connectivity at full precision for independent comparison.
int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s INPUT.bdf READBACK.bdf\n", argv[0]);
    return 2;
  }

  CutCell::ReadNastranSurfaceMeshLongFormat(argv[1], 1.0);
  CutCell::SaveNastranSurfaceMeshLongFormat(argv[2]);
  std::printf("AMPS geometry readback: %d points, %d triangles\n",
              CutCell::nBoundaryTriangleNodes, CutCell::nBoundaryTriangleFaces);
}
