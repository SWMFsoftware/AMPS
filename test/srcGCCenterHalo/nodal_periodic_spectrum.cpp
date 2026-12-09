// Standalone discrete Fourier check, including an odd physical period that
// the linked AMPS doubled-root fixture cannot generate.
#include "composite_nodal.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>

namespace ECSIM=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace N=ECSIM::CompositeNodal;

int main() {
  const double pi=std::acos(-1.);
  using Complex=std::complex<double>;
  for (int n:{4,5,6}) {
    std::vector<N::Leaf> leaves;
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) for (int k=0;k<n;++k)
      leaves.push_back({{i,j,k},1});
    const N::Operator op(leaves,1.,1,{{n,n,n},{}});
    if (op.nodes.size()!=leaves.size()) return 1;
    int nullity=0;
    double error=0., separation=10.;
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) for (int k=0;k<n;++k) {
      const N::Vector theta{2*pi*i/n,2*pi*j/n,2*pi*k/n};
      N::Vector derivative{};
      for (int d=0;d<3;++d)
        derivative[d]=2*std::sin(theta[d]/2)*std::cos(theta[(d+1)%3]/2)*std::cos(theta[(d+2)%3]/2);
      double strength=0.;
      for (double x:derivative) strength+=x*x;
      if (strength>1e-20) separation=std::min(separation,std::sqrt(strength));
      nullity+=strength>1e-20 ? 1 : 3;
      for (int f=0;f<3;++f) {
        N::Values re(op.volume.size()), im(re.size());
        for (std::size_t a=0;a<op.nodes.size();++a) {
          const auto x=op.nodes[a];
          const double phase=theta[0]*x[0]+theta[1]*x[1]+theta[2]*x[2];
          re[3*a+f]=std::cos(phase);
          im[3*a+f]=std::sin(phase);
        }
        const auto real=op.Curl(re),imag=op.Curl(im);
        for (std::size_t l=0;l<leaves.size();++l) {
          const auto x=leaves[l].lower;
          const double phase=theta[0]*(x[0]+.5)+theta[1]*(x[1]+.5)+theta[2]*(x[2]+.5);
          for (int d=0;d<3;++d) {
            const double a=(f==(d+2)%3 ? derivative[(d+1)%3] : 0.)-
                           (f==(d+1)%3 ? derivative[(d+2)%3] : 0.);
            const Complex expected=Complex(0.,a)*std::polar(1.,phase);
            error=std::max(error,std::abs(Complex(real[3*l+d],imag[3*l+d])-expected));
          }
        }
      }
    }
    const int expected=n*n*n+(n%2 ? 2 : 6*n-2);
    std::printf("N=%d nullity=%d expected=%d smallest nonzero singular value=%.8g Fourier action error=%.8g\n",
                n,nullity,expected,separation,error);
    if (nullity!=expected || !std::isfinite(error) || error>2e-13) return 1;
  }
}
