#pragma once

#include "whole_edge_line.h"
#include <map>
#include <utility>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::WholeEdge {

using Field=std::vector<double>;
using Row=std::vector<std::pair<int,double>>;
inline constexpr double gaussPoints[]={-.8611363115940526,-.3399810435848563,.3399810435848563,.8611363115940526};
inline constexpr double gaussWeights[]={.3478548451374539,.6521451548625461,.6521451548625461,.3478548451374539};

inline Row nonzero(const std::map<int,double>& a) {
  Row r; for(auto [i,w]:a) if(w!=0.) r.emplace_back(i,w);
  return r;
}

// Each transverse line may be shared by coarse and fine x-slabs. P samples
// a single coarse polynomial at child nodes (0-forms) or integrates it
// on child intervals (1-forms). S selects even nodes or sums the two child
// integrals. SP=I and differentiation commutes with both transfers.
class Axis {
  bool nested;
  std::vector<double> uniform(int n,double h) {
    std::vector<double> x(n+1); for(int i=0;i<=n;++i) x[i]=i*h; return x;
  }
  static Row raw(const LineShape& shape,bool interval) {
    Row r;
    for(int j=0;j<4;++j) {
      double w=(interval ? shape.integral : shape.node)[j];
      if(w!=0.) r.emplace_back(shape.ids[j],w);
    }
    return r;
  }
public:
  Line fine,coarse;
  std::array<std::vector<Row>,2> prolong,gram;
  Axis(int n,double h,bool refine):nested(refine),fine(uniform(refine?2*n:n,refine?h/2:h)),coarse(uniform(n,h)) {
    for(int k=0;k<2;++k) {
      for(int j=0;j<fine.size();++j) {
        if(!nested) {prolong[k].push_back({{j,1.}}); continue;}
        const int i=j/2;
        const auto middle=coarse.shape(i,.5);
        if(k==0) prolong[k].push_back(j%2 ? raw(middle,false) : Row{{i,1.}});
        else {
          // The half integral equals the primitive difference from the
          // left endpoint to the midpoint (or from midpoint to right).
          std::map<int,double> half;
          for(int a=0;a<3;++a) {
            double w=0.; for(int b=a+1;b<4;++b) w+=middle.node[b];
            w-=(a==0 ? 1.:0.);
            half[middle.ids[a]]=j%2 ? (a==1 ? 1.:0.)-w : w;
          }
          prolong[k].push_back(nonzero(half));
        }
      }
      std::vector<std::map<int,double>> mass(fine.size());
      for(int i=0;i<fine.size();++i) for(int q=0;q<4;++q) {
        const auto s=shape(i,.5*(gaussPoints[q]+1.),k);
        const double measure=.5*gaussWeights[q]*fine.width(i);
        for(auto [a,u]:s) for(auto [b,v]:s) mass[a][b]+=measure*u*v;
      }
      for(const auto& row:mass) gram[k].push_back(nonzero(row));
    }
  }
  Row shape(int i,double t,bool interval) const {
    const Row f=raw(fine.shape(i,t),interval);
    if(!nested) return f;
    // Standard cubic interpolants on two resolutions do NOT nest. Enforce
    // R_f = R_f^0 + (R_c-R_f^0 P) S on the whole fine layer. Thus R_f P
    // equals the coarse trace at every particle, while the fine-node
    // values / fine-edge integrals are preserved. This handles both sides
    // of each planar join. Crossing refinement planes are outside scope.
    const Row c=raw(coarse.shape(i/2,.5*((i%2)+t)),interval);
    std::map<int,double> defect,weights;
    for(auto [a,v]:c) defect[a]+=v;
    for(auto [a,v]:f) {
      weights[a]+=v;
      for(auto [b,p]:prolong[interval][a]) defect[b]-=v*p;
    }
    for(auto [a,v]:defect) {
      weights[2*a]+=v;
      if(interval) weights[2*a+1]+=v;
    }
    return nonzero(weights);
  }
};

// Full 3-D periodic Cartesian slab complex. Coarse x intervals use coarse
// transverse edges and faces. At an interface the x-node plane belongs to
// the coarse trace. The neighboring fine interval owns its interior DOFs.
// A temporary tensor grid with fine y,z resolution permits sum-factorized
// Hodge stars. Only independent physical integrals enter the Krylov vector.
class SlabSpace {
  struct Plane {int offset,ny,nz; bool coarse;};
  using Planes=std::array<std::vector<Plane>,3>;
  std::array<Planes,2> physical;
  std::array<std::vector<Row>,2> xGram;
  int totals[2]{};
  int ny,nz;
  static bool interval(int degree,int d,int axis) {return degree==1 ? d==axis : d!=axis;}
  int idx(int x,int y,int z) const {return (x*ny+y)*nz+z;}
  int planeSize() const {return nx()*ny*nz;}
public:
  Line x;
  Axis y,z;
  SlabSpace(std::vector<double> knots,int coarseY,int coarseZ,double h,bool mixed):
    ny(coarseY*(mixed?2:1)),nz(coarseZ*(mixed?2:1)),x(std::move(knots)),
    y(coarseY,h,mixed),z(coarseZ,h,mixed) {
    for(int k=0;k<2;++k) {
      std::vector<std::map<int,double>> mass(nx());
      for(int i=0;i<nx();++i) for(int q=0;q<4;++q) {
        const auto s=x.shape(i,(1.+gaussPoints[q])/2);
        const auto& w=k ? s.integral:s.node;
        for(int j=0;j<4;++j) for(int l=0;l<4;++l)
          mass[s.ids[j]][s.ids[l]]+=gaussWeights[q]*x.width(i)*.5*w[j]*w[l];
      }
      for(const auto& row:mass) xGram[k].push_back(nonzero(row));
    }
    for(int degree:{1,2}) for(int d=0;d<3;++d) for(int i=0;i<nx();++i) {
      const int prev=(i+nx()-1)%nx();
      const bool coarse=mixed && (x.width(i)==h || (!interval(degree,d,0) && x.width(prev)==h));
      const int a=coarse?coarseY:ny,b=coarse?coarseZ:nz;
      physical[degree-1][d].push_back({totals[degree-1],a,b,coarse});
      totals[degree-1]+=a*b;
    }
  }
  int nx() const {return x.size();}
  int size(int degree) const {return totals[degree-1];}
  int virtualSize() const {return 3*planeSize();}
  // The diagonal of P^T M_E P is available without assembling the 3-D
  // matrix. Each master column is one x-plane times a transverse tensor
  // product. Include off-diagonal fine metric terms inside P^T M P.
  Field electricDiagonal() const {
    auto diagonal=[](const std::vector<Row>& gram) {
      Field out(gram.size());
      for(std::size_t i=0;i<gram.size();++i)
        for(auto [j,w]:gram[i]) if(j==static_cast<int>(i)) out[i]=w;
      return out;
    };
    auto transverse=[&](const Axis& axis,int type,bool coarse) {
      if(!coarse) return diagonal(axis.gram[type]);
      Field out(axis.coarse.size());
      const auto& P=axis.prolong[type];
      for(std::size_t i=0;i<P.size();++i)
        for(auto [j,m]:axis.gram[type][i]) for(auto [a,u]:P[i])
          for(auto [b,v]:P[j]) if(a==b) out[a]+=m*u*v;
      return out;
    };
    Field out(size(1));
    for(int d=0;d<3;++d) {
      auto dx=diagonal(xGram[d==0]);
      for(bool coarse:{false,true}) {
        const auto dy=transverse(y,d==1,coarse),dz=transverse(z,d==2,coarse);
        for(int i=0;i<nx();++i) {
          const auto& p=physical[0][d][i];
          if(p.coarse!=coarse) continue;
          for(int j=0;j<p.ny;++j) for(int k=0;k<p.nz;++k)
            out[p.offset+j*p.nz+k]=dx[i]*dy[j]*dz[k];
        }
      }
    }
    return out;
  }
  // Expand (primal) and accumulate its algebraic transpose (dual).
  // A primal restriction S, used to store curl, is a separate operation.
  Field transfer(int degree,const Field& in,bool transpose=false) const {
    Field out(transpose?size(degree):virtualSize());
    for(int d=0;d<3;++d) for(int i=0;i<nx();++i) {
      const auto& p=physical[degree-1][d][i];
      const int offset=d*planeSize()+idx(i,0,0);
      if(!p.coarse) {
        const int src=transpose?offset:p.offset,dst=transpose?p.offset:offset;
        std::copy_n(in.begin()+src,ny*nz,out.begin()+dst);
      } else for(int j=0;j<ny;++j) for(int k=0;k<nz;++k) {
        const int fine=offset+j*nz+k;
        for(auto [b,u]:y.prolong[interval(degree,d,1)][j])
          for(auto [c,v]:z.prolong[interval(degree,d,2)][k]) {
            const int coarse=p.offset+b*p.nz+c;
            if(transpose) out[coarse]+=u*v*in[fine];
            else out[fine]+=u*v*in[coarse];
          }
      }
    }
    return out;
  }
  Field restrictPrimal(int degree,const Field& v) const {
    Field out(size(degree));
    for(int d=0;d<3;++d) for(int i=0;i<nx();++i) {
      const auto& p=physical[degree-1][d][i];
      const int stride=p.coarse?2:1;
      for(int j=0;j<p.ny;++j) for(int k=0;k<p.nz;++k)
        for(int a=0;a<=int(p.coarse && interval(degree,d,1));++a)
          for(int b=0;b<=int(p.coarse && interval(degree,d,2));++b)
            out[p.offset+j*p.nz+k]+=v[d*planeSize()+idx(i,stride*j+a,stride*k+b)];
    }
    return out;
  }
  Field virtualMetric(int degree,Field v) const {
    Field out(v.size());
    for(int axis=0;axis<3;++axis) {
      for(int d=0;d<3;++d) {
        const int type=interval(degree,d,axis);
        const auto& gram=axis==0?xGram[type]:axis==1?y.gram[type]:z.gram[type];
        for(int i=0;i<nx();++i) for(int j=0;j<ny;++j) for(int k=0;k<nz;++k) {
          const int a=axis==0?i:axis==1?j:k;
          const int stride=axis==0?ny*nz:axis==1?nz:1;
          const int row=d*planeSize()+idx(i,j,k);
          double sum=0.; for(auto [b,w]:gram[a]) sum+=w*v[row+(b-a)*stride];
          out[row]=sum;
        }
      }
      v.swap(out);
    }
    return v;
  }
  Field metric(int degree,const Field& v) const {
    return transfer(degree,virtualMetric(degree,transfer(degree,v)),true);
  }
  Field virtualCurl(const Field& v,bool transpose=false) const {
    Field out(v.size());
    for(int d=0;d<3;++d) for(int i=0;i<nx();++i) for(int j=0;j<ny;++j) for(int k=0;k<nz;++k) {
      const int a=(d+1)%3,b=(d+2)%3,id=idx(i,j,k);
      const int next[]={idx((i+1)%nx(),j,k),idx(i,(j+1)%ny,k),idx(i,j,(k+1)%nz)};
      const int base=planeSize();
      if(transpose) {
        const double u=v[d*base+id];
        out[b*base+next[a]]+=u; out[b*base+id]-=u;
        out[a*base+next[b]]-=u; out[a*base+id]+=u;
      } else out[d*base+id]=(v[b*base+next[a]]-v[b*base+id])-(v[a*base+next[b]]-v[a*base+id]);
    }
    return out;
  }
  Field curl(const Field& e) const {return restrictPrimal(2,virtualCurl(transfer(1,e)));}
  Field ampere(const Field& b) const {
    return transfer(1,virtualCurl(virtualMetric(2,transfer(2,b)),true),true);
  }
  // Lift the plane-wave coefficients (per unit transverse measure) only
  // to initialize or to provide a Krylov starting guess. The endpoint
  // state, operator and convergence certificate have all three dimensions.
  Field lift(int degree,const Field& axial) const {
    Field out(size(degree));
    for(int d=0;d<3;++d) for(int i=0;i<nx();++i) {
      const auto& p=physical[degree-1][d][i];
      const double hy=y.fine.knots.back()/p.ny,hz=z.fine.knots.back()/p.nz;
      const double u=axial[3*i+d]*(interval(degree,d,1)?hy:1.)*(interval(degree,d,2)?hz:1.);
      std::fill_n(out.begin()+p.offset,p.ny*p.nz,u);
    }
    return out;
  }
  // Physical cut fluxes and maximum volume-normalized div B. The
  // virtual-cell enlargement is a commuting geometric subdivision.
  std::array<long double,4> flux(const Field& b) const {
    auto v=transfer(2,b); std::array<long double,4> out{};
    for(int i=0;i<nx();++i) for(int j=0;j<ny;++j) for(int k=0;k<nz;++k) {
      int id=idx(i,j,k),s=planeSize();
      if(!i) out[0]+=v[id];
      if(!j) out[1]+=v[s+id];
      if(!k) out[2]+=v[2*s+id];
      const long double net=(v[idx((i+1)%nx(),j,k)]-v[id])+(v[s+idx(i,(j+1)%ny,k)]-v[s+id])+
                            (v[2*s+idx(i,j,(k+1)%nz)]-v[2*s+id]);
      out[3]=std::max(out[3],std::abs(net)/(x.width(i)*y.fine.width(j)*z.fine.width(k)));
    }
    return out;
  }
  struct Stencil {
    std::array<std::array<Row,2>,3> axis;
  };
  Stencil stencil(int i,const std::array<double,3>& pos) const {
    Stencil s;
    const auto sx=x.shape(i,(pos[0]-x.knots[i])/x.width(i));
    for(int type=0;type<2;++type) {
      const auto& w=type?sx.integral:sx.node;
      for(int j=0;j<4;++j) if(w[j]!=0.) s.axis[0][type].emplace_back(sx.ids[j],w[j]);
      for(int d:{1,2}) {
        const auto& ax=d==1?y:z;
        const double t=pos[d]/ax.fine.width(0);
        int cell=static_cast<int>(std::floor(t));
        s.axis[d][type]=ax.shape((cell%ax.fine.size()+ax.fine.size())%ax.fine.size(),t-cell,type);
      }
    }
    return s;
  }
  // The scatter below traverses exactly the gather coefficients in
  // reverse. This is the H^T current required by the PIC work identity.
  template<bool Scatter>
  void sample(int degree,const Stencil& s,[[maybe_unused]] const double* field,[[maybe_unused]] double* dual,double* vector) const {
    for(int d=0;d<3;++d) {
      const auto& X=s.axis[0][interval(degree,d,0)];
      const auto& Y=s.axis[1][interval(degree,d,1)];
      const auto& Z=s.axis[2][interval(degree,d,2)];
      [[maybe_unused]] double result=0.;
      for(auto [i,wx]:X) for(auto [j,wy]:Y) {
        const int start=d*planeSize()+idx(i,j,0);
        if constexpr(Scatter) {
          const double a=vector[d]*wx*wy;
          for(auto [k,wz]:Z) dual[start+k]+=a*wz;
        } else {
          double zsum=0.; for(auto [k,wz]:Z) zsum+=wz*field[start+k];
          result+=wx*wy*zsum;
        }
      }
      if constexpr(!Scatter) vector[d]=result;
    }
  }
};
} // namespace PIC::FieldSolver::Electromagnetic::ECSIM::WholeEdge
