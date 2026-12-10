#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::WholeEdge {

// One periodic coordinate of the tensor whole-edge reconstruction. The knots
// have length units. A nodal coefficient is a point value; an interval
// coefficient is an oriented integral, so its evaluation weights have units
// of inverse length. A width change is handled in physical coordinates.
struct LineShape {
  std::array<int,4> ids{};
  std::array<double,4> node{}, integral{};
};

class Line {
public:
  std::vector<double> knots;
  struct Cell {
    std::array<int,4> ids;
    std::array<double,4> t,inverse;
  };
  std::vector<Cell> cells;
  explicit Line(std::vector<double> points):knots(std::move(points)) {
    int n=size();
    if(n<4) throw std::invalid_argument("whole-edge line needs four periodic intervals");
    for(int i=0;i<n;++i)
      if(!(width(i)>0.) || !std::isfinite(width(i))) throw std::invalid_argument("invalid whole-edge interval");
    cells.resize(n);
    for(int i=0;i<n;++i) {
      auto& c=cells[i];
      for(int j=0;j<4;++j) c.ids[j]=(i+j-1+n)%n;
      c.t={-width(c.ids[0])/width(i),0.,1.,1.+width(c.ids[2])/width(i)};
      for(int j=0;j<4;++j) {
        double product=1.;
        for(int k=0;k<4;++k) if(k!=j) product*=c.t[j]-c.t[k];
        c.inverse[j]=1./product;
      }
    }
  }
  int size() const {return static_cast<int>(knots.size())-1;}
  double width(int i) const {return knots[i+1]-knots[i];}
  LineShape shape(int i,double t) const {
    const auto& c=cells[i];
    LineShape result;
    result.ids=c.ids;
    std::array<double,4> derivative{};
    for(int j=0;j<4;++j) {
      const double a=t-c.t[(j+1)%4],b=t-c.t[(j+2)%4],d=t-c.t[(j+3)%4];
      result.node[j]=a*b*d*c.inverse[j];
      derivative[j]=(a*b+b*d+d*a)*c.inverse[j]/width(i);
    }
    // Differentiate the cubic interpolant of a primitive whose consecutive
    // increments are the three supplied integrals. Thus d(Nv)/dx = I(Gv)
    // exactly in polynomial arithmetic, and the central interval integrates
    // back to its own coefficient. The fourth integral weight stays zero.
    result.integral[2]=derivative[3];
    result.integral[1]=derivative[2]+result.integral[2];
    result.integral[0]=derivative[1]+result.integral[1];
    return result;
  }
};
} // namespace PIC::FieldSolver::Electromagnetic::ECSIM::WholeEdge
