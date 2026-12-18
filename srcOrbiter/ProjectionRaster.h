// Projected silhouette for the Orbiter drag normalization.
// The geometry and raster operations are independent of PIC and MPI so
// the same production kernel can be exercised against a polygon union.
#ifndef AMPS_ORBITER_PROJECTION_RASTER_H
#define AMPS_ORBITER_PROJECTION_RASTER_H

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace Orbiter::Projection {

constexpr int MinPixels=16;
constexpr int MaxPixels=8192;
constexpr int DefaultPixels=2000;
// This is the lowest tested power-of-two refinement of the legacy grid
// that met the 0.1% maximum area-difference test on the 50 GOCE headings.
constexpr int DefaultPixelCenterPixels=4000;

extern bool Configured;
extern bool PixelCenter;
extern int Pixels;
extern bool WriteMap;

using Point3=std::array<double,3>;
using Point2=std::array<double,2>;
using Triangle2=std::array<Point2,3>;

struct cPlane {
  Point3 Origin,U,V;

  // Retain the in-plane axis convention of Vector3D::GetNormFrame.
  // The origin is subtracted before projection to avoid losing precision
  // when the entire mesh has a large common coordinate offset.
  cPlane(const Point3 &flow,const Point3 &origin) : Origin(origin) {
    Point3 d=flow;
    Normalize(d);
    U=std::abs(d[0])>1e-5 ? Point3{-d[1],d[0],0.0} : Point3{0.0,d[2],-d[1]};
    Normalize(U);
    V={d[1]*U[2]-d[2]*U[1],d[2]*U[0]-d[0]*U[2],d[0]*U[1]-d[1]*U[0]};
  }

  Point2 Project(const Point3 &point) const {
    Point2 p{};
    for (int i=0;i<3;++i) {
      const double x=point[i]-Origin[i];
      p[0]+=U[i]*x;
      p[1]+=V[i]*x;
    }
    if (!std::isfinite(p[0]) || !std::isfinite(p[1])) {
      throw std::invalid_argument("Nonfinite projected mesh coordinate");
    }
    return p;
  }

  Point2 MapOffset() const {
    Point2 p{};
    for (int i=0;i<3;++i) {
      p[0]+=U[i]*Origin[i];
      p[1]+=V[i]*Origin[i];
    }
    return p;
  }

private:
  static void Normalize(Point3 &v) {
    const double scale=std::max({std::abs(v[0]),std::abs(v[1]),std::abs(v[2])});
    if (!(scale>0.0) || !std::isfinite(scale)) {
      throw std::invalid_argument("Projection needs a finite nonzero flow direction");
    }
    for (double &x : v) x/=scale;
    const double length=std::hypot(v[0],v[1],v[2]);
    if (!(length>0.0) || !std::isfinite(length)) {
      throw std::invalid_argument("Projection needs a finite nonzero flow direction");
    }
    for (double &x : v) x/=length;
  }
};

class cPixelRaster {
  int n;
  Point2 lower,step;
  std::vector<unsigned char> map;

  void SetSpan(int row,int first,int last) {
    int begin=row*n+first;
    const int end=row*n+last+1;
    // Treat a horizontal span as a range of bits. Fill whole bytes at
    // once and OR the partial bytes so adjacent spans can share a byte.
    for (;begin<end && begin%8!=0;++begin) map[begin/8]|=1u<<(begin%8);
    if (end-begin>=8) {
      std::fill(map.begin()+begin/8,map.begin()+end/8,0xff);
      begin=end-end%8;
    }
    for (;begin<end;++begin) map[begin/8]|=1u<<(begin%8);
  }

public:
  cPixelRaster(int pixels,const Point2 &min,const Point2 &max)
    : n(pixels),lower(min),step{} {
    if (n<MinPixels || n>MaxPixels) throw std::invalid_argument("Unsupported projection grid size");
    for (int i=0;i<2;++i) {
      step[i]=(max[i]-min[i])/n;
      if (!(step[i]>0.0) || !std::isfinite(step[i])) {
        throw std::invalid_argument("Projected mesh bounding box has zero or nonfinite extent");
      }
    }
    map.resize((n*n+7)/8);
  }

  void AddTriangle(const Triangle2 &projected) {
    // Pixel coordinates keep the center tests simple and make boundary
    // clipping independent of the physical units. Mark the centers inside
    // each triangle, including those on its boundary. A union takes one
    // bit per pixel even when facets overlap in the silhouette.
    Triangle2 t=projected;
    for (Point2 &p : t) for (int i=0;i<2;++i) {
      p[i]=(p[i]-lower[i])/step[i];
      if (!std::isfinite(p[i])) throw std::invalid_argument("Nonfinite raster coordinate");
    }
    const double p=(t[1][0]-t[0][0])*(t[2][1]-t[0][1]);
    const double q=(t[2][0]-t[0][0])*(t[1][1]-t[0][1]);
    // Edge-on faces have no silhouette area. Treat a determinant lost
    // to roundoff as zero so the grid cannot count an edge as a full strip.
    if (std::abs(p-q)<=32*std::numeric_limits<double>::epsilon()*(std::abs(p)+std::abs(q))) return;
    const double top=std::max({t[0][1],t[1][1],t[2][1]});
    const double bottom=std::min({t[0][1],t[1][1],t[2][1]});
    const int firstRow=static_cast<int>(std::clamp(std::ceil(bottom-0.5),0.0,double(n)));
    const int lastRow=static_cast<int>(std::clamp(std::floor(top-0.5),-1.0,double(n-1)));

    for (int j=firstRow;j<=lastRow;++j) {
      const double y=j+0.5;
      double left=std::numeric_limits<double>::infinity();
      double right=-left;
      for (int e=0;e<3;++e) {
        const Point2 *a=&t[e],*b=&t[(e+1)%3];
        if ((*a)[1]>(*b)[1]) std::swap(a,b);
        if (y<(*a)[1] || y>(*b)[1]) continue;
        if ((*a)[1]==(*b)[1]) {
          // A horizontal edge lying on this row contributes both endpoints.
          left=std::min({left,(*a)[0],(*b)[0]});
          right=std::max({right,(*a)[0],(*b)[0]});
          continue;
        }
        // Order edge endpoints by ordinate before interpolation. Two
        // triangles sharing the edge then calculate the same crossing.
        // At a vertex use its exact abscissa to close either adjacent edge.
        const double x=y==(*a)[1] ? (*a)[0] : y==(*b)[1] ? (*b)[0] :
            (*a)[0]+(y-(*a)[1])/((*b)[1]-(*a)[1])*((*b)[0]-(*a)[0]);
        left=std::min(left,x);
        right=std::max(right,x);
      }
      const int first=static_cast<int>(std::clamp(std::ceil(left-0.5),0.0,double(n)));
      const int last=static_cast<int>(std::clamp(std::floor(right-0.5),-1.0,double(n-1)));
      // Clamp each axis before linearizing the address. A point on the
      // right edge cannot spill into the next row or the padded bits.
      if (first<=last) SetSpan(j,first,last);
    }
  }

  std::vector<unsigned char> &Map() { return map; }
  const std::vector<unsigned char> &Map() const { return map; }

  bool Contains(int i,int j) const {
    const int bit=j*n+i;
    return (map[bit/8] & (1u<<(bit%8)))!=0;
  }

  int Count() const {
    int count=0;
    for (unsigned char byte : map) {
      // Add the set bits only. Padding remains zero after all rank unions.
      for (;byte;byte&=byte-1) ++count;
    }
    return count;
  }

  double Area() const { return Count()*(step[0]*step[1]); }

  Point2 Center(int i,int j) const {
    return {lower[0]+(i+0.5)*step[0],lower[1]+(j+0.5)*step[1]};
  }
};

} // namespace Orbiter::Projection

#endif
