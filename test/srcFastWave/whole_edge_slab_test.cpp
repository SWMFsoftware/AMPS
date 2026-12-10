// Standalone microscopic controls for the same operators used in the linked
// compact plasma test. Use 3-D fields with no transverse symmetry to expose
// hanging-trace errors that a normally incident plane wave cannot excite.
#include "../../src/pic/ecsim/whole_edge_slab_space.h"
#include <cstdio>
#include <stdexcept>

namespace W=PIC::FieldSolver::Electromagnetic::ECSIM::WholeEdge;
using Vector=std::array<double,3>;
using W::Field;

double dot(const Field& v,const Field& w) {
  long double s=0.;
  for(std::size_t i=0;i<v.size();++i) s+=static_cast<long double>(v[i])*w[i];
  return s;
}
double maximumDifference(const Field& a,const Field& b) {
  double worst=0.;
  for(std::size_t i=0;i<a.size();++i) worst=std::max(worst,std::abs(a[i]-b[i]));
  return worst;
}
void check(const char* name,double error,double tolerance) {
  std::printf("%s %.17g limit %.17g\n",name,error,tolerance);
  if(!std::isfinite(error) || error>tolerance) throw std::runtime_error(name);
}
Field signal(int n,double phase) {
  Field v(n);
  for(int i=0;i<n;++i) v[i]=std::sin(.37*i+phase)+.71*std::cos(.073*i-phase);
  return v;
}
int main() {
  W::SlabSpace s({0,1,2,2.5,3,3.5,4,5,6,7,8},8,8,1.,true);
  const auto e=signal(s.size(1),.18),b=signal(s.size(2),.23);
  const auto curl=s.curl(e),fineE=s.transfer(1,e),fineB=s.transfer(2,b);
  check("independent-curl versus child-face circulation",
        maximumDifference(s.transfer(2,curl),s.virtualCurl(fineE)),3e-14);
  check("split then sum oriented face flux",maximumDifference(s.restrictPrimal(2,fineB),b),2e-14);
  // A centered fourth-order derivative is exact on these local cubics.
  // Probe all three components in physical coordinates, on each side of
  // both interfaces and close to the periodic seam without straddling a knot.
  double differential=0.;
  const auto expandedCurl=s.transfer(2,curl);
  for(int cell:{0,1,2,5,6,9}) {
    Vector at{s.x.knots[cell]+.43*s.x.width(cell),2.33,1.71},expected{},actual{};
    s.sample<false>(2,s.stencil(cell,at),expandedCurl.data(),nullptr,expected.data());
    for(int axis=0;axis<3;++axis) {
      const double delta=.0125;
      Vector derivative{};
      for(int j:{-2,-1,1,2}) {
        auto shifted=at; shifted[axis]+=j*delta;
        Vector value{};
        s.sample<false>(1,s.stencil(cell,shifted),fineE.data(),nullptr,value.data());
        const double w=(j==-2?1.:j==-1?-8.:j==1?8.:-1.)/(12*delta);
        for(int d=0;d<3;++d) derivative[d]+=w*value[d];
      }
      actual[(axis+2)%3]+=derivative[(axis+1)%3];
      actual[(axis+1)%3]-=derivative[(axis+2)%3];
    }
    for(int d=0;d<3;++d) differential=std::max(differential,std::abs(actual[d]-expected[d]));
  }
  check("point curl of reconstructed E versus reconstructed face curl",differential,3e-12);
  const auto diag=s.electricDiagonal();
  double diagonalError=0.;
  for(std::size_t j=0;j<diag.size();j+=37) {
    Field unit(diag.size()); unit[j]=1.;
    diagonalError=std::max(diagonalError,std::abs(s.metric(1,unit)[j]-diag[j]));
  }
  check("exact diagonal used for 3D GMRES",diagonalError,2e-14);
  const auto f=s.flux(curl);
  double worst=0.; for(auto v:f) worst=std::max(worst,static_cast<double>(std::abs(v)));
  check("div(curl) and all periodic cut fluxes",worst,5e-14);
  const auto energyTerm=dot(curl,s.metric(2,b)),dualTerm=dot(e,s.ampere(b));
  check("Maxwell work transposition",std::abs(energyTerm-dualTerm)/(1+std::abs(energyTerm)),2e-13);
  if(!(dot(e,s.metric(1,e))>0. && dot(b,s.metric(2,b))>0.)) throw std::runtime_error("positive metric");
  double trace=0.,unmatched=0.,particleWork=0.;
  for(int i:{1,5,9}) {
    const int j=(i+1)%s.nx();
    const Vector left{s.x.knots[i+1],.37,2.63},right{s.x.knots[j],.37,2.63};
    for(int degree:{1,2}) {
      const auto& v=degree==1?fineE:fineB;
      Vector a{},bval{};
      s.sample<false>(degree,s.stencil(i,left),v.data(),nullptr,a.data());
      s.sample<false>(degree,s.stencil(j,right),v.data(),nullptr,bval.data());
      for(int d=0;d<3;++d) if((degree==1)==(d!=0)) trace=std::max(trace,std::abs(a[d]-bval[d]));
      const Vector force{.9,-.3,.7};
      auto weight=force;
      Field work(v.size());
      s.sample<true>(degree,s.stencil(i,left),nullptr,work.data(),weight.data());
      const double predicted=force[0]*a[0]+force[1]*a[1]+force[2]*a[2];
      particleWork=std::max(particleWork,std::abs(dot(v,work)-predicted));
    }
  }
  // Cubic data away from a periodic seam would be exact even for some
  // incorrect interface rules. Exercise the documented non-nesting witness
  // with arbitrary coarse data. Directly rebuilding the fine polynomial
  // from the same child moments must give a resolvably different trace.
  const auto coarse=signal(8,.27);
  for(int form:{0,1}) for(int i=0;i<16;++i) {
    const auto& axis=s.y;
    Field child(16);
    for(int j=0;j<16;++j) for(auto [k,w]:axis.prolong[form][j]) child[j]+=w*coarse[k];
    const double t=.37;
    const auto cs=axis.coarse.shape(i/2,((i%2)+t)/2),fs=axis.fine.shape(i,t);
    double exact=0.,naive=0.,matched=0.;
    for(int k=0;k<4;++k) {
      exact+=(form?cs.integral:cs.node)[k]*coarse[cs.ids[k]];
      naive+=(form?fs.integral:fs.node)[k]*child[fs.ids[k]];
    }
    for(auto [k,w]:axis.shape(i,t,form)) matched+=w*child[k];
    trace=std::max(trace,std::abs(matched-exact));
    unmatched=std::max(unmatched,std::abs(naive-exact));
  }
  check("shared pointwise trace including both joins and seam",trace,3e-14);
  check("particle scatter is transpose of gather",particleWork,3e-14);
  if(!(unmatched>1e-4)) throw std::runtime_error("negative control failed to resolve unmatched trace");
  std::printf("unmatched-trace negative control %.17g\n",unmatched);
}
