#pragma once
#include "population_types.h"
#include <stdexcept>

namespace PIC::ParticlePopulation {
// All extents and positions below use a common Cartesian length unit and
// origin at the Moon. Fields may be in any common unit. The complete cell
// participates in the mask, including tangencies at a buffered boundary.
struct RegionMask {
  bool downstream=false,lateral=false;
  bool combined() const {return downstream || lateral;}
};
RegionMask CoarseRegions(const Vec& low,const Vec& high,double patchHalfWidth,double coarseSpacing);

enum class LineTest { Clear, Contact, Invalid };
// Only two Clear results (imposed AND local pre-sweep B) permit a forecast.
// This test supplies no authority for electron intervention.
LineTest BufferedLine(const Vec& centre,const Vec& widths,double bufferHalfWidth,const Vec& field) noexcept;
bool ClosedSphereCell(const Vec& low,const Vec& high,double radius) noexcept;
bool ClosedSphereSegment(const Vec& start,const Vec& end,double radius) noexcept;

// Query the mesh topology, including other ranks' covered coarse parents,
// without accessing a remote block or list. count is the coarse lattice
// shape. Use signed 64-bit offsets to avoid wrapping at the lower face.
template<class Covered>
bool InCoarseCollar(CellKey cell,const std::array<std::uint32_t,3>& count,int depth,Covered covered) {
  if (depth!=1 && depth!=2) throw std::invalid_argument("invalid interface collar depth");
  if (cell.level!=0) return false;
  if (cell.i>=count[0] || cell.j>=count[1] || cell.k>=count[2])
    throw std::out_of_range("coarse cell outside lattice");
  for (int i=-depth;i<=depth;++i) for (int j=-depth;j<=depth;++j)
    for (int k=-depth;k<=depth;++k) {
      const std::int64_t x=std::int64_t(cell.i)+i,y=std::int64_t(cell.j)+j,z=std::int64_t(cell.k)+k;
      if (x<0 || x>=count[0] || y<0 || y>=count[1] || z<0 || z>=count[2]) continue;
      if (covered(CellKey{0,std::uint32_t(x),std::uint32_t(y),std::uint32_t(z)})) return true;
    }
  return false;
}
}
