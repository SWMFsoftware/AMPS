// Stand-alone attribution experiment for the cold and warm Phase 5 inputs.
// Evaluate the physical injection process in face-tile coordinates, without
// AMPS tree, particle lists, MPI or field solve. Keep the production thermal
// quantile to isolate floating-point grouping in the geometric transformation.
#include "ecsim/rectangular_reservoir.h"
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
using U=std::uint64_t;
using Vec=std::array<double,3>;
using Digest=std::array<U,3>;
using PIC::FieldSolver::Electromagnetic::ECSIM::RectangularReservoir::IncomingNormal;
constexpr U seed=8301;
constexpr unsigned n=32;
// These are the two-push cards' LUNAR_PILOT_NUMERICS values. The world
// box is [0,4)^3, in units of 3,396 km and c_sim=3,000 km/s. Each tile
// and the injection clock are defined at the *same* finest scale on
// C16 and U32. n here is the number of face tiles along one axis.
constexpr double h=4./n, lengthM=3396000, c=3000000.;
constexpr double dt=.088339222614840993, density=35.398785335746595;
constexpr double weight=density*h*h*h/8.;
constexpr Vec drift{{-300000./c,0.,0.}};

// This is the experiment's *existing* deterministic key and receipt protocol
// for the four C16/U32 cases. Addition and XOR both wrap at 64 bits.
U mix(U x) {
  x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
  x=(x^(x>>27))*0x94d049bb133111ebULL;
  return x^(x>>31);
}
U bits(double x) {
  U u;
  std::memcpy(&u,&x,sizeof u);
  return u;
}
void include(Digest& d,int s,const Vec& x,const Vec& v) {
  U r=mix(s+761u);
  for(double y:x) r=mix(r^bits(y));
  for(double y:v) r=mix(r^bits(y));
  r=mix(r^bits(weight));
  d[0]++;
  d[1]+=r;
  d[2]^=r;
}
std::string text(const Digest& d) {
  std::ostringstream out;
  out<<d[0]<<' '<<std::hex<<std::setfill('0')<<std::setw(16)<<d[1]<<' '<<std::setw(16)<<d[2];
  return out.str();
}
void check(bool ok,const std::string& why) {
  if(!ok) throw std::logic_error(why);
}

// Read the original archived launch and inlet lines in each test. No
// hardcoded target checksum is built into the replay.
std::array<std::string,3> archive(const std::string& folder) {
  std::ifstream source(folder+"/stdout.log");
  if(!source) throw std::runtime_error(folder+" missing stdout.log");
  std::array<std::string,3> receipt{};
  std::string input;
  while(std::getline(source,input)) {
    if(input.rfind("WIND_TUPLES ",0)) continue;
    std::istringstream row(input);
    std::string tag,stream;
    int step=-1;
    if(!(row>>tag>>stream>>step) || step<0 || step>2 ||
       stream!=(step?"inlet":"launch") || !receipt[step].empty())
      throw std::runtime_error(folder+" malformed or duplicated WIND_TUPLES");
    std::getline(row>>std::ws,receipt[step]);
  }
  for(const auto& r:receipt)
    if(r.empty()) throw std::runtime_error(folder+" missing receipt");
  return receipt;
}

struct Sweep {
  std::array<Digest,3> digests{};
  unsigned proposed=0,rejected=0,different=0,differentContact=0;
  double dx=0,dc=0;
  U ulps=0;
  void add(int s,const Vec& v,int face,int tileA,int tileB,double u,double z,double age) {
    proposed++;
    const int d=face/2, a=(d+1)%3, b=(d+2)%3;
    std::array<Vec,3> q{},x{};
    for(Vec& p:q) p[d]=face%2 ? 4. : 0.;
    auto compare=[&](int axis,int tile,double draw) {
      // C16 forms an odd-tile position relative to the left endpoint
      // of a two-tile coarse leaf. U32 forms it relative to the actual
      // fine tile. Regrouping U32 uses only known tile parity, and does
      // not move a cell, add a draw or change thermalization.
      q[0][axis]=(tile/2)*(2*h) + h*(tile%2 + draw);
      q[1][axis]=tile*h + h*draw;
      const double low=tile*h;
      const double shift=tile&1;
      q[2][axis]=(low-h*shift)+h*(shift+draw);
      check(bits(q[0][axis])==bits(q[2][axis]),"regrouped contact mismatch");
      if(q[0][axis]!=q[1][axis]) {
        check(tile%2==1,"a zero-subtile offset changed arithmetic");
        dc=std::max(dc,std::abs(q[0][axis]-q[1][axis]));
      }
    };
    compare(a,tileA,u);
    compare(b,tileB,z);
    differentContact+=q[0]!=q[1];
    // During this fractional injection clock the path is a straight line
    // in a convex box. A second outward crossing before insertion is
    // equivalent to an endpoint outside the box. Skip that pair, even
    // though in and out BOTH belong to the independent face flux ledger.
    bool accepted[3]={true,true,true};
    for(int m=0;m<3;++m) {
      for(int k=0;k<3;++k) {
        x[m][k]=q[m][k]+age*v[k];
        if(k==d && face%2 && x[m][k]==4.) x[m][k]=std::nextafter(4.,0.);
        if(x[m][k]<0 || x[m][k]>=4.) accepted[m]=false;
      }
    }
    check(accepted[0]==accepted[1] && accepted[1]==accepted[2],"changed rim-exit test");
    if(!accepted[0]) { rejected++; return; }
    for(int m=0;m<3;++m) include(digests[m],s,x[m],v);
    different+=x[0]!=x[1];
    for(int k=0;k<3;++k) {
      check(bits(x[0][k])==bits(x[2][k]),"regrouped position mismatch");
      const U left=bits(x[0][k]),right=bits(x[1][k]);
      ulps=std::max(ulps,std::max(left,right)-std::min(left,right));
      dx=std::max(dx,std::abs(x[0][k]-x[1][k]));
    }
  }
};

Sweep sample(int push,double kelvin) {
  Sweep result;
  for(int face=0;face<6;++face) {
    const int d=face/2, a=(d+1)%3, b=(d+2)%3;
    const double sign=face%2 ? -1. : 1.;
    for(int s=0;s<2;++s) {
      const double mass=1.67262158e-27/(s?1.:16.);
      const double sigma=std::sqrt(1.380649e-23*kelvin/mass)/c;
      const IncomingNormal bath(sign*drift[d],sigma);
      // For inward speed a, the flux is proportional to a times its
      // drifted Maxwellian, hence the use of the bath flux integral
      // both for Poisson intensity and for the normal-speed quantile.
      // Draw velocity, transverse position and age ONCE for the three
      // coordinate groupings. No stream depends on physical ownership.
      const long double expected=density*bath.FluxSpeed()*h*h*dt/weight;
      if(!expected) continue;
      for(unsigned tile=0;tile<n*n;++tile) {
        const U key=mix(mix(seed)^mix(20+face)^mix(tile+0x5328c027ULL)^
                        mix(push+0x97661a9bULL)^mix(s+0x10076113ULL));
        std::mt19937_64 engine(key);
        auto uniform=[&]{return std::ldexp(static_cast<double>(engine()>>11)+.25,-53);};
        std::poisson_distribution<int> count{double(expected)};
        std::normal_distribution<double> thermal;
        const int m=count(engine);
        for(int k=0;k<m;++k) {
          Vec v=drift;
          v[d]=sign*bath.Sample(uniform());
          v[a]+=sigma*thermal(engine);
          v[b]+=sigma*thermal(engine);
          const double u=uniform();
          const double z=uniform();
          const double age=dt*uniform();
          result.add(s,v,face,tile%n,tile/n,u,z,age);
        }
      }
    }
  }
  return result;
}
}

int main(int argc,char** argv) {
  try {
    if(argc!=2 && argc!=3) throw std::runtime_error("inlet REFERENCE2_DIR [GROUPED_DIR]");
    std::cout<<std::setprecision(17);
    for(bool warm:{false,true}) {
      const std::string root=argv[1],suffix=warm?"-warm-8301-":"-cold-8301-";
      const auto c16=archive(root+"/native"+suffix+"ordinary");
      const auto u32=archive(root+"/native"+suffix+"uniform");
      check(c16[0]==u32[0],"launch unmatched");
      check(c16==archive(root+"/nodal"+suffix+"ordinary"),"C16 native/nodal");
      check(u32==archive(root+"/nodal"+suffix+"uniform"),"U32 native/nodal");
      if(argc==3) for(const std::string solver:{"native","nodal"}) {
        const auto folder=std::string(argv[2])+"/"+solver+suffix+"uniform-control";
        check(c16==archive(folder),folder+" grouped U32 does not match C16");
      }
      for(int step:{1,2}) {
        const auto s=sample(step,warm?60000.:0.);
        std::cout<<"temperature_K="<<(warm?60000:0)<<" push="<<step<<" proposed="<<s.proposed
                 <<" rim="<<s.rejected<<" changed_contacts="<<s.differentContact
                 <<" changed_positions="<<s.different<<" max_contact_code="<<s.dc
                 <<" max_dx_code="<<s.dx<<" max_dx_m="<<s.dx*lengthM
                 <<" max_dx_fraction_h="<<s.dx/h<<" max_ulp="<<s.ulps<<'\n';
        std::cout<<"  C16 "<<text(s.digests[0])<<"\n  U32 "<<text(s.digests[1])
                 <<"\n  regrouped_U32 "<<text(s.digests[2])<<'\n';
        check(text(s.digests[0])==c16[step],"C16 hash mismatch");
        check(text(s.digests[1])==u32[step],"U32 hash mismatch");
        check(s.different && s.digests[0]==s.digests[2],"U32 grouping failed");
      }
    }
    std::cout<<"PASS 16 linked inlet receipts, 4 grouped U32 replays\n";
    if(argc==3) std::cout<<"PASS 8 grouped U32 linked inlet receipts\n";
    else std::cout<<"SKIPPED linked grouped U32, no GROUPED_DIR supplied\n";
  } catch(const std::logic_error& e) {
    std::cerr<<"FAIL "<<e.what()<<'\n';
    return 1;
  } catch(const std::exception& e) {
    std::cerr<<"ERROR "<<e.what()<<'\n';
    return 2;
  }
}
