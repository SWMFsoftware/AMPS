#pragma once

#include "ecsim/whole_edge_line.h"

namespace FastWaveFields {

// Galerkin restriction of the three-component Maxwell cochains to fields
// invariant in y,z. Each coefficient is per unit transverse edge/area;
// the metric includes the actual cross-section so a physical marker scatters
// its full represented charge. The AMPS particle mesh and mover stay 3-D.
class ReconstructedSlab {
  using Block=std::array<double,16>;
  std::vector<Block> nodeGram,integralGram;
  Values metric(const Values& v,bool electric) const {
    Values out(v.size());
    for(int i=0;i<line.size();++i) {
      const auto& ids=line.cells[i].ids;
      for(int d=0;d<3;++d) {
        const auto& gram=(electric==(d==0)) ? integralGram[i] : nodeGram[i];
        for(int j=0;j<4;++j) for(int k=0;k<4;++k)
          out[3*ids[j]+d]+=gram[4*j+k]*v[3*ids[k]+d];
      }
    }
    return out;
  }
public:
  E::WholeEdge::Line line;
  double area;
  std::vector<int> cellLine;
  Values diagonal;

  ReconstructedSlab(const std::vector<N::Leaf>& leaves,double tick,double length,double area):
      line([&] {
        std::map<int,int> width;
        for(const auto& leaf:leaves) {
          const auto entry=width.emplace(leaf.lower[0],leaf.width);
          Require(entry.first->second==leaf.width,"whole-edge packet requires transverse-invariant slabs");
        }
        Values knots;
        Require(!width.empty(),"whole-edge packet has no physical cells");
        const int first=width.begin()->first;
        int next=first;
        for(const auto& [x,w]:width) {
          Require(next==x,"whole-edge packet axial tiling has overlap or gap");
          knots.push_back(tick*x);
          next+=w;
        }
        Require(tick*(next-first)==length,"whole-edge packet axial period mismatch");
        knots.push_back(tick*next);
        return knots;
      }()),area(area),diagonal(3*line.size()) {
    Values covered(line.size());
    for(const auto& leaf:leaves) {
      const int i=std::lower_bound(line.knots.begin(),line.knots.end(),leaf.lower[0]*tick)-line.knots.begin();
      cellLine.push_back(i);
      covered[i]+=std::pow(leaf.width*tick,2);
    }
    for(double transverse:covered) Require(transverse==area,"whole-edge packet incomplete transverse coverage");
    nodeGram.resize(line.size());
    integralGram.resize(line.size());
    // Four-point Gauss-Legendre integrates products of cubics exactly.
    // Particle quadrature is the independent load in the actual AMPS lists.
    constexpr double xi[]={-.8611363115940526,-.3399810435848563,.3399810435848563,.8611363115940526};
    constexpr double w[]={.3478548451374539,.6521451548625461,.6521451548625461,.3478548451374539};
    for(int i=0;i<line.size();++i) {
      for(int g=0;g<4;++g) {
        const auto s=line.shape(i,.5*(1+xi[g]));
        const double volume=.5*w[g]*line.width(i)*area;
        for(int j=0;j<4;++j) for(int k=0;k<4;++k) {
          nodeGram[i][4*j+k]+=volume*s.node[j]*s.node[k];
          integralGram[i][4*j+k]+=volume*s.integral[j]*s.integral[k];
        }
      }
      for(int j=0;j<4;++j) for(int d=0;d<3;++d)
        diagonal[3*line.cells[i].ids[j]+d]+=(d==0 ? integralGram : nodeGram)[i][5*j];
    }
  }
  E::WholeEdge::LineShape shape(int leaf,double x) const {
    const int i=cellLine[leaf];
    return line.shape(i,(x-line.knots[i])/line.width(i));
  }
  Values electricMetric(const Values& e) const {return metric(e,true);}
  Values magneticMetric(const Values& b) const {return metric(b,false);}
  Values curl(const Values& e) const {
    Values b(e.size());
    // Stokes on the oriented y,z-normal faces gives minus delta E_z,
    // plus delta E_y. No reconstructed point derivative enters Faraday.
    for(int i=0;i<line.size();++i) {
      const int j=(i+1)%line.size();
      b[3*i+1]=e[3*i+2]-e[3*j+2];
      b[3*i+2]=e[3*j+1]-e[3*i+1];
    }
    return b;
  }
  Values ampere(const Values& b) const {
    const auto dual=magneticMetric(b);
    Values e(b.size());
    for(int i=0;i<line.size();++i) {
      const int prev=(i+line.size()-1)%line.size();
      e[3*i+1]=dual[3*prev+2]-dual[3*i+2];
      e[3*i+2]=dual[3*i+1]-dual[3*prev+1];
    }
    return e;
  }
};
} // namespace FastWaveFields
