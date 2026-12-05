// Exercise only arithmetic on serialized affine geometry and post-advection
// binary64 inputs. There is no production WKB solve or collision event here.
// Hex output retains the x87 operands for an independent 256-bit check.
#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <iostream>

int main() {
  if (LDBL_MANT_DIG!=64) return 2;
  int n=0;
  double strain;
  std::cout<<std::hexfloat;
  while(std::cin>>strain) {
    std::array<double,5> edges;
    for(auto& e:edges)if(!(std::cin>>e)||!(e>0))return 3;
    const long double stretch=std::exp(static_cast<long double>(strain));
    if(!(stretch>1))return 4;
    std::array<long double,5> preimage;
    for(unsigned k=0;k<edges.size();++k) {
      // phi_k = k_edge exp(int S dt) is shared by bins k-1 and k.
      preimage[k]=edges[k]*stretch;
      std::cout<<"preimage "<<n<<' '<<k<<' '<<stretch<<' '<<preimage[k]<<'\n';
    }
    const long double lo=edges.front(),hi=preimage.front();
    const long double x=(hi-lo)/lo,y=std::log1p(x);
    std::cout<<"libm "<<n<<' '<<x<<' '<<y<<' '<<std::expm1(y)<<'\n';
    for(unsigned b=0;b<2;++b) {
      std::array<double,4> wave;
      for(auto& w:wave)if(!(std::cin>>w)||!(w>=0))return 5;
      for(unsigned j=0;j<wave.size();++j) {
        long double sum=0;
        for(unsigned old=0;old<wave.size();++old) {
          const long double left=std::max(preimage[j],static_cast<long double>(edges[old]));
          const long double right=std::min(preimage[j+1],static_cast<long double>(edges[old+1]));
          if(right<=left)continue;
          // Flat-per-k magnetic density: integral over the overlap, using
          // the map's actual rounded preimage coordinates at BOTH ends.
          const long double piece=wave[old]*(right-left)/(static_cast<long double>(edges[old+1])-edges[old]);
          sum+=piece;
          std::cout<<"overlap "<<n<<' '<<b<<' '<<j<<' '<<old<<' '<<left<<' '
                   <<right<<' '<<piece<<' '<<sum<<'\n';
        }
      }
    }
    ++n;
  }
  return std::cin.eof()&&n==8?0:1;
}
