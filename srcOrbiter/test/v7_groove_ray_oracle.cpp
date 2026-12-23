// Independent finite-body ray integration for the V7 groove benchmark.
// This file builds without AMPS headers and contains no production mover code.
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace {
using Vec = std::array<double, 3>;

Vec operator+(const Vec& a, const Vec& b) {
  return {a[0]+b[0], a[1]+b[1], a[2]+b[2]};
}
Vec operator-(const Vec& a, const Vec& b) {
  return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}
Vec operator*(double s, const Vec& a) {
  return {s*a[0], s*a[1], s*a[2]};
}
double dot(const Vec& a, const Vec& b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Vec cross(const Vec& a, const Vec& b) {
  return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
double norm(const Vec& a) { return std::sqrt(dot(a,a)); }
Vec unit(const Vec& a) { return (1.0/norm(a))*a; }

struct Basis {
  Vec x,y;
  explicit Basis(const Vec& axis) {
    // The helper axis stays away from parallel to avoid a small cross product.
    x=unit(cross(std::abs(axis[2])<0.8 ? Vec{0,0,1} : Vec{1,0,0},axis));
    y=cross(axis,x);
  }
};

struct Triangle {
  Vec a,n,gradU,gradV;
  Basis basis;
  Triangle(const Vec& p0, const Vec& p1, const Vec& p2)
    : a(p0), n(unit(cross(p1-p0,p2-p0))), basis(n) {
    // Plane intersection followed by two barycentric coordinates. The dual
    // basis is precomputed so it is independent of the incident direction.
    const auto e=p1-p0,f=p2-p0;
    const auto nn=cross(e,f);
    gradU=(1.0/dot(nn,nn))*cross(f,nn);
    gradV=(1.0/dot(nn,nn))*cross(nn,e);
  }
};

struct Hit {
  const Triangle* face=nullptr;
  double t=std::numeric_limits<double>::infinity();
};

Hit first_hit(const std::vector<Triangle>& faces, const Vec& x, const Vec& direction,
              double min_distance) {
  Hit hit;
  for (const auto& f: faces) {
    const double incidence=dot(direction,f.n);
    if (incidence>=0.0) continue;
    const double t=dot(f.a-x,f.n)/incidence;
    if (t<=min_distance || t>=hit.t) continue;
    const auto relative=x+t*direction-f.a;
    const double u=dot(relative,f.gradU),v=dot(relative,f.gradV);
    // A ray exactly on a triangle edge has probability zero under the
    // continuous reservoir. This tolerance consistently includes that edge.
    if (u>=-2.0e-13 && v>=-2.0e-13 && u+v<=1+2.0e-13) hit={&f,t};
  }
  return hit;
}

Vec diffuse_direction(const Triangle& f, double u, double phi) {
  // Uniform disk coordinates in the tangent plane, projected to the upper
  // hemisphere, integrate the Lambert cosine measure for the view factor.
  return std::sqrt(u)*(std::cos(phi)*f.basis.x+std::sin(phi)*f.basis.y)
    +std::sqrt(1.0-u)*f.n;
}
}

extern "C" int groove_trace(const double* triangles, std::size_t n_faces,
                             const double* points, std::size_t n_points,
                             int stride, int max_hits, int diffuse, double radius,
                             double mean_wall_speed, double* totals) {
  // Columns 0..2 are physical reservoir velocity [m/s]. Columns 3,4
  // choose the launch point on the disk perpendicular to that velocity.
  // The remaining pairs are independent cosine directions for diffuse hits.
  if (n_faces==0 || max_hits<1 || radius<=0 || stride<5 ||
      (diffuse && (stride<5+2*max_hits || mean_wall_speed<=0))) return 1;
  std::vector<Triangle> faces;
  faces.reserve(n_faces);
  for (std::size_t i=0;i<n_faces;++i) {
    const double* p=triangles+9*i;
    faces.emplace_back(Vec{p[0],p[1],p[2]},Vec{p[3],p[4],p[5]},Vec{p[6],p[7],p[8]});
    for (int j=0;j<3;++j) if (norm(Vec{p[3*j],p[3*j+1],p[3*j+2]})>=radius) return 2;
  }
  std::array<long double,14> sum{};
  const double two_pi=2*std::acos(-1.0), epsilon=1.0e-11*radius;
  for (std::size_t i=0;i<n_points;++i) {
    const double* p=points+i*stride;
    const Vec incoming{p[0],p[1],p[2]};
    const double speed=norm(incoming);
    if (!(std::isfinite(speed) && speed>0)) return 3;
    auto direction=(1.0/speed)*incoming;
    const Basis transverse(direction);
    // Every parallel ray intersecting the enclosing sphere is represented
    // once. The sampling plane is strictly upstream of the entire body.
    auto x=(-2.0*radius)*direction+radius*std::sqrt(p[3])*
      (std::cos(two_pi*p[4])*transverse.x+std::sin(two_pi*p[4])*transverse.y);
    auto hit=first_hit(faces,x,direction,epsilon);
    int traversed=0;
    Vec first{},outgoing{};
    while (hit.face!=nullptr && traversed<max_hits) {
      x=x+hit.t*direction;
      if (diffuse) {
        direction=diffuse_direction(*hit.face,p[5+2*traversed],two_pi*p[6+2*traversed]);
        // Effusive speed is independent of direction. Once the ray's
        // geometry is fixed, its conditional mean speed is sufficient
        // for every outgoing momentum moment at the common temperature.
        outgoing=mean_wall_speed*direction;
      }
      else {
        direction=direction-2.0*dot(direction,hit.face->n)*hit.face->n;
        outgoing=speed*direction;
      }
      if (traversed==0) first=outgoing;
      ++traversed;
      hit=first_hit(faces,x,direction,epsilon);
    }
    if (!traversed) continue;
    if (hit.face!=nullptr) {
      // Retain unresolved weight so the caller can reject an incomplete
      // oracle, rather than silently treating a censored trajectory as escape.
      sum[12]+=speed;
      sum[13]+=1;
      continue;
    }
    for (int j=0;j<3;++j) {
      sum[j]+=speed*(incoming[j]-outgoing[j]);
      sum[3+j]+=speed*(first[j]-outgoing[j]);
      sum[6+j]+=speed*(incoming[j]-first[j]);
    }
    sum[9]+=speed;
    sum[10]+=speed*(traversed-1);
    sum[11]+=1;
  }
  for (std::size_t i=0;i<sum.size();++i) totals[i]=sum[i];
  return 0;
}
