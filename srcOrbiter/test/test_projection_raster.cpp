// Tests and a numerical driver for the production Orbiter raster kernel.
#include "../ProjectionRaster.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Orbiter::Projection::cPixelRaster;
using Orbiter::Projection::cPlane;
using Orbiter::Projection::Point2;
using Orbiter::Projection::Point3;
using Orbiter::Projection::Triangle2;
using Triangle3=std::array<Point3,3>;

void Check(bool condition,const std::string &description) {
  if (!condition) throw std::runtime_error(description);
}

cPixelRaster Project(const std::vector<Triangle3> &faces,const Point3 &flow,int n) {
  const cPlane plane(flow,faces.front().front());
  Point2 lower{},upper{};
  std::vector<Triangle2> projected;
  for (const Triangle3 &face : faces) {
    Triangle2 p{};
    for (int i=0;i<3;++i) {
      p[i]=plane.Project(face[i]);
      for (int axis=0;axis<2;++axis) {
        lower[axis]=std::min(lower[axis],p[i][axis]);
        upper[axis]=std::max(upper[axis],p[i][axis]);
      }
    }
    projected.push_back(p);
  }
  cPixelRaster raster(n,lower,upper);
  for (const Triangle2 &p : projected) raster.AddTriangle(p);
  return raster;
}

void Fixtures() {
  const Triangle2 left{{Point2{0,0},Point2{1,0},Point2{0,1}}};
  const Triangle2 right{{Point2{1,1},Point2{0,1},Point2{1,0}}};
  constexpr int n=17; // deliberately packs row ends and padding in partial bytes
  auto raster=[&]() { return cPixelRaster(n,{0,0},{1,1}); };
  auto lower=raster();
  lower.AddTriangle(left);
  Check(lower.Count()==n*(n+1)/2,"closed half square has the wrong pixel count");
  auto reverse=left;
  std::reverse(reverse.begin(),reverse.end());
  lower.AddTriangle(reverse);
  Check(lower.Count()==n*(n+1)/2,"duplicate triangles or winding changed the union");
  auto other=raster();
  other.AddTriangle(right);
  auto whole=raster();
  whole.AddTriangle(left);
  whole.AddTriangle(right);
  auto fakeRanks=lower.Map();
  for (std::size_t i=0;i<fakeRanks.size();++i) fakeRanks[i]|=other.Map()[i];
  Check(whole.Map()==fakeRanks,"OR of partial maps differs from serial union");
  Check(whole.Count()==n*n,"shared edge cracked or padded cells were counted");

  auto clipped=raster();
  clipped.AddTriangle({{Point2{1.1,0},Point2{1.8,0.5},Point2{1.1,1}}});
  Check(clipped.Count()==0,"triangle beyond right bound aliases the next row");
  clipped.AddTriangle({{Point2{-1,0},Point2{-0.1,0.5},Point2{-1,1}}});
  Check(clipped.Count()==0,"triangle beyond left bound aliases the previous row");
  clipped.AddTriangle({{Point2{0,0.5},Point2{0.5,0.5},Point2{1,0.5}}});
  Check(clipped.Count()==0,"an edge-on facet contributed a strip of cells");

  // Two triangles form a square of side one in the x–y plane. Its projection
  // along (3,0,4) is a rectangle of area 4/5. There are no overlap or alias
  // corrections for a rectangle that exactly fills the projected grid.
  Point3 a={0,0,0},b={1,0,0},c={1,1,0},d={0,1,0};
  auto tilted=Project({{a,b,c},{a,c,d}},Point3{3,0,4},257);
  Check(std::abs(tilted.Area()-0.8)<5e-15,"analytic tilted square area disagrees");
  auto headOn=Project({{a,b,c},{a,c,d}},Point3{0,0,2},257);
  Check(std::abs(headOn.Area()-1)<5e-15,"analytic normal-incidence area disagrees");
  std::vector<Triangle3> translated={{a,b,c},{a,c,d}};
  for (auto &face : translated) for (Point3 &v : face) for (double &x : v) x+=1e10;
  auto shifted=Project(translated,Point3{-6,0,-8},257);
  Check(std::abs(shifted.Area()-0.8)<5e-15,
        "translation, flow speed or flow reversal changed the projected area");

  bool caught=false;
  try {
    cPixelRaster bad(n,{0,0},{1,0});
  }
  catch (const std::invalid_argument &) { caught=true; }
  Check(caught,"accepted a zero-width projection grid");
  caught=false;
  try {
    cPlane bad(Point3{0,0,0},Point3{0,0,0});
  }
  catch (const std::invalid_argument &) { caught=true; }
  Check(caught,"accepted zero flow velocity");
}

void ReadCampaign() {
  // Input lines give face count, then three 3D vertices per triangle, a
  // request count, and one grid size plus mesh-frame velocity per request.
  // This adapter performs no numerical evaluations of its own.
  int count;
  Check(bool(std::cin>>count) && count>0,"missing triangle count");
  std::vector<Triangle3> faces(count);
  for (auto &face : faces) for (Point3 &p : face) for (double &x : p) {
    Check(bool(std::cin>>x),"missing triangle coordinate");
  }
  Check(bool(std::cin>>count) && count>0,"missing request count");
  std::cout<<std::setprecision(17);
  for (int row=0;row<count;++row) {
    Point3 flow{};
    int n;
    Check(bool(std::cin>>n>>flow[0]>>flow[1]>>flow[2]),"missing request");
    auto r=Project(faces,flow,n);
    std::cout<<n<<" "<<r.Count()<<" "<<r.Area()<<"\n";
  }
}
}

int main(int argc,char **argv) {
  try {
    if (argc==1) {
      Fixtures();
      std::cout<<"Orbiter pixel-center projection fixtures passed\n";
    }
    else if (argc==2 && std::string(argv[1])=="--stdin") ReadCampaign();
    else throw std::runtime_error("Usage: test_projection_raster [--stdin]");
  }
  catch (const std::exception &error) {
    std::cerr<<error.what()<<"\n";
    return 1;
  }
}
