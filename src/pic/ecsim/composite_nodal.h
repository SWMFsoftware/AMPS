#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <stdexcept>
#include <vector>

#include "periodic_field_keys.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal {

using Point = std::array<int,3>;          // integer ticks on the physical AMPS tree
using Vector = std::array<double,3>;
using Values = std::vector<double>;
using Row = std::map<std::size_t,double>;

struct Leaf {
  Point lower;
  int width;
};

inline Point Corner(const Leaf& leaf, unsigned corner) {
  auto point=leaf.lower;
  for (int d=0;d<3;++d)
    if (corner&(1u<<d)) point[d]+=leaf.width;
  return point;
}

inline double CIC(const Vector& relative, unsigned corner) {
  double result=1.;
  for(int d=0;d<3;++d) result*=(corner&(1u<<d)) ? relative[d] : 1.-relative[d];
  return result;
}

class Operator {
  using Trace = std::map<Point,double>;
  std::vector<std::array<Row,8>> trace;
  std::vector<std::array<Row,3>> curl;
  std::vector<double> leafVolume;
  double tick;

public:
  std::vector<Point> nodes;
  Values volume;

  Operator(const std::vector<Leaf>& leaves, double tickSize, int coarseWidth,
           const PeriodicFieldKeys& keys={}) : tick(tickSize) {
    // A fine corner on a coarse leaf is constrained by that leaf's
    // multilinear trace. At a shared coarse edge or face all candidate
    // traces must give the same coefficients on physical master nodes.
    std::map<Point,Trace> rules;
    std::map<Point,const Leaf*> coarseLeaves;
    for(const Leaf& leaf:leaves) for(unsigned c=0;c<8;++c)
      rules.try_emplace(Corner(leaf,c));
    for(const auto& leaf:leaves)
      if (leaf.width==coarseWidth) coarseLeaves.emplace(leaf.lower,&leaf);
    for(auto& [point,rule]:rules) {
      // Only the eight coarse origin keys below or above a local corner
      // can contain it. Query these keys rather than scanning the tree.
      std::array<std::array<int,2>,3> starts{};
      for(int d=0;d<3;++d) {
        int offset=point[d]%coarseWidth;
        if (offset<0) offset+=coarseWidth;
        const int floor=point[d]-offset;
        starts[d]={floor,offset==0 ? floor-coarseWidth : floor};
      }
      for(int i:starts[0]) for(int j:starts[1]) for(int k:starts[2]) {
        const auto neighbor=coarseLeaves.find({i,j,k});
        if(neighbor==coarseLeaves.end()) continue;
        const auto& coarse=*neighbor->second;
        Vector x{};
        bool contains=true;
        for(int d=0;d<3;++d) {
          x[d]=double(point[d]-coarse.lower[d])/coarse.width;
          contains &= x[d]>=0. && x[d]<=1.;
        }
        if(!contains) continue;
        Trace found;
        for(unsigned c=0;c<8;++c)
          if(const double s=CIC(x,c); s!=0.) found.emplace(Corner(coarse,c),s);
        if(!rule.empty() && found!=rule)
          throw std::logic_error("composite nodal: incompatible coarse traces");
        rule=std::move(found);
      }
      if(rule.empty()) rule.emplace(point,1.);
    }
    // Find hanging traces with unwrapped coordinates first. The fixed 2:1
    // patch is interior, so both traces at each outer seam have the same
    // resolution. Identify independent masters on opposite faces, edges
    // and corners only after computing the local CIC restrictions.
    std::map<Point,std::size_t> masters;
    for(const auto& [point,row]:rules)
      if(row==Trace{{point,1.}}) {
        const auto canonical=keys.Canonical(point);
        if(masters.emplace(canonical,nodes.size()).second) nodes.push_back(canonical);
      }
    volume.resize(3*nodes.size());
    trace.resize(leaves.size());
    curl.resize(leaves.size());
    for(std::size_t l=0;l<leaves.size();++l) {
      const auto& cell=leaves[l];
      const double h=cell.width*tick;
      const double w=h*h*h;
      leafVolume.push_back(w);
      for(unsigned c=0;c<8;++c) {
        // D = diag(P^T V_corner 1). This row-sum lumping is paired with
        // the leaf volumes in the transpose curl and the field energy.
        for(const auto& [point,s]:rules.at(Corner(cell,c))) {
          const auto i=masters.at(keys.Canonical(point));
          trace[l][c][i]+=s;
          for(int d=0;d<3;++d) volume[3*i+d]+=w*s/8.;
          for(int d=0;d<3;++d) {
            const int a=(d+1)%3,b=(d+2)%3;
            const auto sign=[c](int axis) { return (c&(1u<<axis)) ? 1. : -1.; };
            // Cell-centred curl of P E: take the difference of the four
            // point averages on opposite faces divided by h.
            curl[l][d][3*i+b]+=sign(a)*s/(4*h);
            curl[l][d][3*i+a]-=sign(b)*s/(4*h);
          }
        }
      }
    }
  }

  // Read-only leaf rows for preconditioner assembly. These rows have already
  // folded hanging corners and identified periodic copies. Products such as
  // (C^T V C)_ii must use the combined master coefficient before squaring.
  const auto& CornerTrace(std::size_t l) const { return trace.at(l); }
  const auto& CurlRows(std::size_t l) const { return curl.at(l); }
  double CellVolume(std::size_t l) const { return leafVolume.at(l); }

  Row Shape(std::size_t l, const Leaf& cell, const Vector& position) const {
    Vector x{};
    for(int d=0;d<3;++d) x[d]=(position[d]/tick-cell.lower[d])/cell.width;
    Row weights;
    for(unsigned c=0;c<8;++c)
      for(const auto& [i,p]:trace[l][c]) weights[i]+=p*CIC(x,c);
    return weights;
  }

  static Vector Gather(const Row& shape, const Values& field) {
    Vector value{};
    for(const auto& [i,w]:shape)
      for(int d=0;d<3;++d) value[d]+=w*field[3*i+d];
    return value;
  }

  static void Scatter(const Row& shape, const Vector& value, double scale, Values& out) {
    for(const auto& [i,w]:shape)
      for(int d=0;d<3;++d) out[3*i+d]+=scale*w*value[d];
  }

  Values Curl(const Values& electric) const {
    Values out(3*trace.size());
    for(std::size_t l=0;l<curl.size();++l)
      for(int d=0;d<3;++d)
        for(const auto& [i,coefficient]:curl[l][d]) out[3*l+d]+=coefficient*electric[i];
    return out;
  }

  Values CurlTranspose(const Values& magnetic) const {
    Values out(volume.size());
    for(std::size_t l=0;l<curl.size();++l)
      for(int d=0;d<3;++d)
        for(const auto& [i,coefficient]:curl[l][d])
          out[i]+=coefficient*leafVolume[l]*magnetic[3*l+d];
    return out;
  }

  Values MagneticNodes(const Values& centered) const {
    // A leaf-volume weighted nodal projection supplies one old magnetic
    // field to both rotation and mover. This bounded closure extends the
    // usual eight-centre average to hanging nodes and physical walls.
    Values out(volume.size());
    for(std::size_t l=0;l<trace.size();++l)
      for(const auto& shape:trace[l])
        for(const auto& [i,p]:shape)
          for(int d=0;d<3;++d) out[3*i+d]+=leafVolume[l]*p*centered[3*l+d]/8.;
    for(std::size_t i=0;i<out.size();++i) out[i]/=volume[i];
    return out;
  }

  std::vector<Row> AffineMagneticProjection(const std::vector<Leaf>& leaves,
                                             const PeriodicFieldKeys& keys) const {
    // This optional reconstruction changes the old B sample, which
    // affects both the rotation response and the drift. Start from each
    // master's contribution in the volume-weighted average. Find the
    // smallest weighted change that reproduces all affine fields.
    //
    // For normalized weights w0 with centroid displacement mu and
    // covariance Q, the corrected coefficient is
    // w = w0 [1 - (d-mu)^T Q^-1 mu]. It keeps sum w = 1 and sets
    // sum w d = 0. The symmetrically supported uniform nodes have mu=0.
    // Displacements are measured in unwrapped, local ticks. A global
    // affine field in a seam-normal direction is not periodic.
    std::vector<Row> rows(nodes.size());
    for (std::size_t l=0;l<leaves.size();++l)
      for (const auto& local:trace[l])
        for (const auto& [i,p]:local) rows[i][l]+=p*leafVolume[l]/(8*volume[3*i]);
    // At a closed box face the incident centres can all lie on one plane.
    // No weights on that plane can reproduce an affine normal gradient at
    // the wall. Extend the physical support inward by one vertex ring,
    // keeping a volume-weighted prior for the constrained moment fit below.
    // This extrapolates B to the wall for the force/response gather. It is
    // independent of the PEC tangential constraint on the electric solve.
    if(keys.period==Point{} && !nodes.empty()) {
      Point lo=nodes.front(),hi=lo;
      for(const auto& p:nodes) for(int d=0;d<3;++d) {
        lo[d]=std::min(lo[d],p[d]); hi[d]=std::max(hi[d],p[d]);
      }
      const auto incident=rows;
      for(std::size_t i=0;i<nodes.size();++i) {
        bool wall=false;
        for(int d=0;d<3;++d) wall|=nodes[i][d]==lo[d] || nodes[i][d]==hi[d];
        if(!wall) continue;
        Row support;
        for(const auto& entry:incident[i]) for(const auto& vertex:trace[entry.first])
          for(const auto& master:vertex) for(const auto& neighbor:incident[master.first])
            support.emplace(neighbor.first,leafVolume[neighbor.first]);
        double total=0.;
        for(const auto& entry:support) total+=entry.second;
        for(auto& entry:support) entry.second/=total;
        rows[i]=std::move(support);
      }
    }
    for (std::size_t i=0;i<nodes.size();++i) {
      const auto offset=[&](std::size_t l) {
        Vector displacement{};
        for (int d=0;d<3;++d) {
          double x=leaves[l].lower[d]+.5*leaves[l].width-nodes[i][d];
          const int count=keys.period[d];
          if (count) x-=count*std::floor(x/count+.5);
          displacement[d]=x;
        }
        return displacement;
      };
      Vector mean{};
      for (const auto& [l,w]:rows[i]) {
        const auto dx=offset(l);
        for (int d=0;d<3;++d) mean[d]+=w*dx[d];
      }
      if (mean==Vector{}) continue;
      std::array<Vector,3> chol{};
      for (const auto& [l,w]:rows[i]) {
        const auto dx=offset(l);
        for (int d=0;d<3;++d) for (int e=0;e<=d;++e)
          chol[d][e]+=w*(dx[d]-mean[d])*(dx[e]-mean[e]);
      }
      // Invert Q through its Cholesky factor. Unsupported stencils
      // with coincident or coplanar samples need a different closure.
      for (int d=0;d<3;++d) for (int e=0;e<=d;++e) {
        for (int q=0;q<e;++q) chol[d][e]-=chol[d][q]*chol[e][q];
        if (d==e) {
          if (!(chol[d][e]>0.) || !std::isfinite(chol[d][e]))
            throw std::logic_error("composite nodal: singular affine magnetic support");
          chol[d][e]=std::sqrt(chol[d][e]);
        } else chol[d][e]/=chol[e][e];
      }
      auto correction=mean;
      for (int d=0;d<3;++d) {
        for (int e=0;e<d;++e) correction[d]-=chol[d][e]*correction[e];
        correction[d]/=chol[d][d];
      }
      for (int d=2;d>=0;--d) {
        for (int e=d+1;e<3;++e) correction[d]-=chol[e][d]*correction[e];
        correction[d]/=chol[d][d];
      }
      for (auto& [l,w]:rows[i]) {
        const auto dx=offset(l);
        double scale=1.;
        for (int d=0;d<3;++d) scale-=(dx[d]-mean[d])*correction[d];
        w*=scale;
      }
    }
    return rows;
  }

  double MagneticEnergyNorm(const Values& b) const {
    double norm=0.;
    for(std::size_t l=0;l<leafVolume.size();++l)
      for(int d=0;d<3;++d) norm+=leafVolume[l]*b[3*l+d]*b[3*l+d];
    return norm;
  }
};

} // namespace PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal
