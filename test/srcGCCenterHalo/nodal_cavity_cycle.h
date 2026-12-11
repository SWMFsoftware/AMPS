// Fixed verification-only Galerkin V-cycle. The offline sparse builder uses
// the same prescribed guide and Gauss-site moments for both smoothers. The
// geometry and algebra are checked again on read. The moving-particle system
// being solved never reads a matrix from the file. This replicated study
// implementation is intended for operator experiments on small AMR cavities.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <vector>
namespace NodalCavityCycle {
using Vec=std::vector<double>;
template<class T> void Read(std::istream& f,T* data,std::size_t count) {
  if(!f.read(reinterpret_cast<char*>(data),sizeof(T)*count))
    throw std::runtime_error("bounded cavity: truncated cycle file");
}
struct Rows {
  int n=0,m=0;
  std::vector<int> offsets,index;
  Vec values;
  void Load(std::istream& f,int rows,int cols) {
    int h[3]; Read(f,h,3); n=h[0]; m=h[1];
    if(rows!=n || cols!=m || h[2]<0 || h[2]>static_cast<long long>(n)*m)
      throw std::runtime_error("bounded cavity: invalid cycle dimensions");
    offsets.resize(n+1); index.resize(h[2]); values.resize(h[2]);
    Read(f,offsets.data(),offsets.size()); Read(f,index.data(),index.size()); Read(f,values.data(),values.size());
    if(offsets.front()!=0 || offsets.back()!=h[2] || !std::is_sorted(offsets.begin(),offsets.end()))
      throw std::runtime_error("bounded cavity: invalid cycle row offsets");
    for(std::size_t k=0;k<index.size();++k)
      if(index[k]<0 || index[k]>=m || !std::isfinite(values[k]))
        throw std::runtime_error("bounded cavity: invalid cycle coefficient");
  }
  Vec Apply(const Vec& x) const {
    Vec y(n);
    for(int i=0;i<n;++i) for(int k=offsets[i];k<offsets[i+1];++k) y[i]+=values[k]*x[index[k]];
    return y;
  }
  Vec Transpose(const Vec& x) const {
    Vec y(m);
    for(int i=0;i<n;++i) for(int k=offsets[i];k<offsets[i+1];++k) y[index[k]]+=values[k]*x[i];
    return y;
  }
  void Substitute(Vec& x,bool lower) const {
    for(int j=0;j<n;++j) {
      const int i=lower ? j : n-1-j;
      double diag=0.;
      for(int k=offsets[i];k<offsets[i+1];++k) {
        if(index[k]==i) diag=values[k];
        else x[i]-=values[k]*x[index[k]];
      }
      if(diag==0.) throw std::runtime_error("bounded cavity: singular coarse triangular factor");
      x[i]/=diag;
    }
  }
};

class Cycle {
  Rows reference,smoother,prolong,lower,upper;
  std::vector<int> rowPermutation,columnPermutation;
  double omega;
public:
  Cycle(const char* path,bool patch,bool body,const std::vector<std::array<int,3>>& nodes,
        const std::vector<std::size_t>& free,double dt,double guide,double density) {
    static_assert(sizeof(int)==4 && sizeof(double)==8);
    std::ifstream f(path,std::ios::binary);
    int h[5]; Read(f,h,5);
    if(h[0]!=(body ? 2602 : 2601) || h[1]!=int(patch) || h[2]!=int(nodes.size()) || h[3]!=int(free.size()) ||
       h[4]<=0 || h[4]>h[3]) throw std::runtime_error("bounded cavity: cycle method/size mismatch");
    double settings[4]; Read(f,settings,4); omega=settings[3];
    if(settings[0]!=dt || settings[1]!=guide || settings[2]!=density || !(omega>0. && omega<=1.))
      throw std::runtime_error("bounded cavity: wrong cycle normalization or relaxation");
    for(const auto& node:nodes) {
      std::array<int,3> key; Read(f,key.data(),3);
      if(key!=node) throw std::runtime_error("bounded cavity: wrong cycle master ordering");
    }
    for(auto i:free) {
      int stored; Read(f,&stored,1);
      if(stored!=int(i)) throw std::runtime_error("bounded cavity: incompatible wall elimination");
    }
    reference.Load(f,h[3],h[3]); smoother.Load(f,h[3],h[3]); prolong.Load(f,h[3],h[4]);
    lower.Load(f,h[4],h[4]); upper.Load(f,h[4],h[4]);
    for(auto* perm:{&rowPermutation,&columnPermutation}) {
      perm->resize(h[4]); Read(f,perm->data(),perm->size());
      auto sorted=*perm; std::sort(sorted.begin(),sorted.end());
      for(int i=0;i<h[4];++i) if(sorted[i]!=i) throw std::runtime_error("bounded cavity: invalid coarse permutation");
    }
    // A deterministic independent application checks the factor permutations,
    // triangulation direction, multiplicity weights, ordering and sweep sign.
    Vec r(h[3]),expected(h[3]); Read(f,r.data(),r.size()); Read(f,expected.data(),expected.size());
    if(f.peek()!=std::ifstream::traits_type::eof()) throw std::runtime_error("bounded cavity: unexpected cycle payload");
    auto z=Apply(r);
    double err=0.,peak=0.;
    for(int i=0;i<h[3];++i) {
      if(!std::isfinite(z[i]) || !std::isfinite(expected[i])) throw std::runtime_error("bounded cavity: nonfinite cycle");
      err=std::max(err,std::abs(z[i]-expected[i])); peak=std::max(peak,std::abs(expected[i]));
    }
    if(!(peak>0.) || err>1e-11*peak) throw std::runtime_error("bounded cavity: cycle action mismatch");
  }

  Vec Apply(const Vec& r) const {
    // z <- omega S r; z <- z + Q (Q^T Aref Q)^-1 Q^T (r-Aref z);
    // z <- z + omega S(r-Aref z). The final physical GMRES residual
    // is computed with the particle response and the original PEC rows.
    auto z=smoother.Apply(r);
    for(auto& v:z) v*=omega;
    auto residual=[&] {
      auto f=reference.Apply(z);
      for(std::size_t i=0;i<f.size();++i) f[i]=r[i]-f[i];
      return f;
    };
    const auto coarser=prolong.Transpose(residual());
    Vec y(coarser.size());
    for(std::size_t i=0;i<y.size();++i) y[rowPermutation[i]]=coarser[i];
    lower.Substitute(y,true); upper.Substitute(y,false);
    Vec xc(y.size());
    for(std::size_t i=0;i<y.size();++i) xc[i]=y[columnPermutation[i]];
    const auto correction=prolong.Apply(xc);
    for(std::size_t i=0;i<z.size();++i) z[i]+=correction[i];
    const auto post=smoother.Apply(residual());
    for(std::size_t i=0;i<z.size();++i) z[i]+=omega*post[i];
    return z;
  }
};
} // namespace NodalCavityCycle
