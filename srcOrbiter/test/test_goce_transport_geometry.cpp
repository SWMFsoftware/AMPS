// Analytic tetrahedron exercises extended-precision checks independently of PIC.
#include "GoceTransportGeometry.h"
#include <cassert>
#include <cstdio>

int main() {
  using namespace GoceTransportGeometry;
  const Vec o{0,0,0},a{1,0,0},b{0,1,0},c{0,0,1};
  Surface tetra;
  tetra.append(o,b,a);
  tetra.append(o,a,c);
  tetra.append(o,c,b);
  tetra.append(a,b,c);
  assert(tetra.occupancy({0.2,0.3,0.1})==Occupancy::inside);
  assert(tetra.occupancy({0.9,0.9,0.9})==Occupancy::outside);
  assert(tetra.occupancy({0.2,0.3,0.0})==Occupancy::ambiguous);
  const auto through=tetra.firstInward({0.2,0.3,-0.1},{0,0,1});
  assert(std::abs(through.clear-0.1L)<1.0e-16L && through.ambiguous==none);
  assert(tetra.firstInward({0.2,0.3,-0.1},{0,0,-1}).clear==none);
  assert(tetra.firstInward({0.0,0.3,-0.1},{0,0,1}).ambiguous!=none);
  assert(tetra.firstInward({0.2,0.3,-0.1},{0,0,0.1}).ambiguous!=none);
  // Outward motion at an impact point must not create a clear incoming
  // crossing even though zero distance coincides with the face plane.
  assert(tetra.firstInward({0.2,0.3,0.0},{0,0,-0.1}).clear==none);
  std::puts("goce transport geometry: 8 checks passed");
}
