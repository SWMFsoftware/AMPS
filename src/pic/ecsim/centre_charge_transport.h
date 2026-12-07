#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <limits>
#include <vector>

// Integrated charge transport for the full-orbit, direct-centre CIC shape.
// This host routine has no AMPS global state. Its caller provides the physical
// uniform Cartesian mesh and the actual realized segment (positions in the
// same length units as h). It can therefore observe a push without changing
// the particle, the Maxwell current, or the field solver's work balance.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::CentreChargeTransport {
using Point=std::array<double,3>;
using Index=std::array<int,3>;

class Grid {
  Point origin,spacing;
  Index cells;
  std::array<bool,3> periodic;

  // z is the position in cell spacings measured from centre 0. Keep periodic
  // coordinates unwrapped until a transfer is emitted. Folding the endpoints
  // here would erase through-flow when a particle winds around the torus.
  Point CentreCoordinates(const Point& point) const {
    Point z{};
    for (int d=0;d<3;++d) {
      const double r=(point[d]-origin[d])/spacing[d];
      // Above 2^51 cell widths binary64 cannot distinguish consecutive
      // half-cell positions reliably. Require a closer origin for that path.
      if (!std::isfinite(r) || std::abs(r)>=0x1p51)
        throw std::invalid_argument("centre charge transport: unresolved coordinate");
      if (periodic[d]) z[d]=r-0.5;
      else {
        // Coordinates of a physical wall and origin + N*h may use two
        // roundings of the same input. Resolve this within the precision
        // of its physical coordinates, before assigning any logical index.
        const double margin=WallTolerance(d)/spacing[d];
        if (r < -margin || r > cells[d]+margin)
          throw std::invalid_argument("centre charge transport: clip the path to the physical box first");
        z[d]=std::clamp(r,0.,double(cells[d]))-0.5;
      }
    }
    return z;
  }

  double WallTolerance(int d) const {
    return 4*std::numeric_limits<double>::epsilon()*
      std::max(std::abs(origin[d]),std::max(std::abs(origin[d]+cells[d]*spacing[d]),cells[d]*spacing[d]));
  }

  int PhysicalIndex(long long i,int d) const {
    if (!periodic[d]) return static_cast<int>(i);
    const int remainder=static_cast<int>(i%cells[d]);
    return remainder<0 ? remainder+cells[d] : remainder;
  }

  struct Pair {
    std::array<long long,2> index;
    std::array<double,2> oldWeight,newWeight;
  };

  // Between two consecutive centre knots each 1-D shape is linear. In the
  // outer half cell a truncated CIC pair has exactly one surviving weight.
  // Renormalizing the tensor shape is equivalent to independently setting
  // that weight to one in each truncated direction on a rectangular mesh.
  Pair Weights(int d,double start,double end) const {
    const auto low=static_cast<long long>(std::floor(start+(end-start)*0.5));
    if (!periodic[d] && (low<0 || low>=cells[d]-1)) {
      const int wallCell=low<0 ? 0 : cells[d]-1;
      return {{wallCell,wallCell},{1.,0.},{1.,0.}};
    }
    const double a=std::clamp(start-low,0.,1.);
    const double b=std::clamp(end-low,0.,1.);
    return {{low,low+1},{1.-a,a},{1.-b,b}};
  }

 public:
  Grid(Point lower,Point widths,Index counts,std::array<bool,3> wraps)
      :origin(lower),spacing(widths),cells(counts),periodic(wraps) {
    for (int d=0;d<3;++d) {
      const double high=origin[d]+cells[d]*spacing[d];
      if (cells[d]<=0 || !(spacing[d]>0.) || !std::isfinite(origin[d]) ||
          !std::isfinite(high) || !(high>origin[d]))
        throw std::invalid_argument("centre charge transport: invalid uniform mesh");
    }
  }

  // add(d,face,T) receives signed charge (not current density) towards +d.
  // The face index is the low face of the cell with that integer index;
  // the high outer plane has index cells[d]. At every interior face the two
  // cells read the *same* T with opposite incidence signs. For either a
  // positive or negative represented charge q the one-push local identity is
  // Q_i(end)-Q_i(start) + sum_d [T_{i+e_d,d}-T_{i,d}] = 0.
  template<class Add> void Segment(const Point& start,const Point& end,double q,Add&& add) const {
    if (!std::isfinite(q)) throw std::invalid_argument("centre charge transport: nonfinite charge");
    const Point a=CentreCoordinates(start),b=CentreCoordinates(end);
    std::vector<double> cuts{0.,1.};
    for (int d=0;d<3;++d) {
      const double low=std::min(a[d],b[d]),high=std::max(a[d],b[d]);
      for (auto knot=static_cast<long long>(std::floor(low))+1;knot<high;++knot)
        cuts.push_back((knot-a[d])/(b[d]-a[d]));
    }
    std::sort(cuts.begin(),cuts.end());
    cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
    for (std::size_t s=1;s<cuts.size();++s) {
      std::array<Pair,3> shape;
      for (int d=0;d<3;++d) {
        const double left=cuts[s-1]==0. ? a[d] : std::fma(cuts[s-1],b[d]-a[d],a[d]);
        const double right=cuts[s]==1. ? b[d] : std::fma(cuts[s],b[d]-a[d],a[d]);
        shape[d]=Weights(d,left,right);
      }
      for (int d=0;d<3;++d) {
        // The axial prefix of -q*dS_low is a transfer across just the face
        // separating the two centres. The transverse weight is the integral
        // of a product of two linear hats. Simpson quadrature is EXACT here:
        // integral_0^1 (a+t da)(b+t db) dt = ab+(a db+b da)/2+da db/3.
        // This choice preserves signed transverse path moments. An ordered
        // move along x then y then z can have the same divergence and still
        // put the charge on physically different faces.
        const double normal=q*(shape[d].newWeight[1]-shape[d].oldWeight[1]);
        if (normal==0.) continue;
        const int u=(d+1)%3,v=(d+2)%3;
        Index face{};
        face[d]=PhysicalIndex(shape[d].index[1],d);
        for (int j=0;j<2;++j) for (int k=0;k<2;++k) {
          const double u0=shape[u].oldWeight[j],u1=shape[u].newWeight[j];
          const double v0=shape[v].oldWeight[k],v1=shape[v].newWeight[k];
          const double transverse=(u0*v0+(u0+u1)*(v0+v1)+u1*v1)/6.;
          if (transverse==0.) continue;
          face[u]=PhysicalIndex(shape[u].index[j],u);
          face[v]=PhysicalIndex(shape[v].index[k],v);
          add(d,face,normal*transverse);
        }
      }
    }
  }

  enum class Crossing { Enter, Leave };

  // At an outer wall the truncated and normalized centre shape still holds
  // the marker's entire signed charge. Transfer its transverse footprint
  // through the physical wall once on deletion, with the opposite sign on
  // injection. Separately deposit the interior segment to/from contact.
  // The geometry service chooses one normal at an edge tie; retain that
  // choice on reversal. A sphere is an interior reservoir: terminate the
  // path at contact and book the retained shape, without an outer-face term.
  template<class Add> void Boundary(const Point& x,double q,int d,bool high,Crossing sense,Add&& add) const {
    if (d<0 || d>=3 || periodic[d] || !std::isfinite(q))
      throw std::invalid_argument("centre charge transport: invalid external face/charge");
    const double wall=origin[d]+(high ? cells[d]*spacing[d] : 0.);
    if (std::abs(x[d]-wall)>WallTolerance(d))
      throw std::invalid_argument("centre charge transport: contact must use the selected wall coordinate");
    const Point z=CentreCoordinates(x);
    const int u=(d+1)%3,v=(d+2)%3;
    const Pair su=Weights(u,z[u],z[u]),sv=Weights(v,z[v],z[v]);
    const double normal=(high ? q : -q)*(sense==Crossing::Leave ? 1. : -1.);
    Index face{};
    face[d]=high ? cells[d] : 0;
    for (int j=0;j<2;++j) for (int k=0;k<2;++k) {
      const double w=su.oldWeight[j]*sv.oldWeight[k];
      if (w==0.) continue;
      face[u]=PhysicalIndex(su.index[j],u);
      face[v]=PhysicalIndex(sv.index[k],v);
      add(d,face,normal*w);
    }
  }
};
}
