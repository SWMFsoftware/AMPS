// Native and standalone FWE29 use this same scorer. Numerical targets are
// compiled from the reviewed L1-X SI trajectory, independently of AMPS.
#include "fwe29_l1x_reference.h"
#include "sep_a5_material_map.h"
#include <array>
#include <bitset>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

int RunChronologyL1X(std::istream&,std::ostream&);
namespace {
namespace A=SEP::Validation::FiniteWaveEnergy::A5;
namespace R=Fwe29XReference;
using Real=long double;
using Raw=std::array<std::map<std::string,std::string>,8>;
constexpr Real Unit=std::numeric_limits<double>::epsilon()/2;
void Require(bool success,const std::string& message) {
  if(!success)throw std::runtime_error("L1-X "+message);
}
class Scorer {
  std::ofstream table;
public:
  explicit Scorer(const std::string& path):table(path) {
    table.exceptions(std::ios::badbit|std::ios::failbit);
    table<<std::setprecision(std::numeric_limits<Real>::max_digits10)
         <<"half_or_K,observable,measured,reference,absolute_allowance\n";
  }
  void Check(unsigned n,const std::string& k,Real actual,Real ref,Real limit) {
    table<<n<<','<<k<<','<<actual<<','<<ref<<','<<limit<<'\n';
    if(!std::isfinite(actual)||!std::isfinite(ref)||!std::isfinite(limit)||limit<0||
       std::fabs(actual-ref)>limit) {
      table.flush();
      std::ostringstream message;
      message<<std::setprecision(16)<<"half "<<n<<' '<<k<<": "<<actual<<" vs "<<ref<<" +/- "<<limit;
      Require(false,message.str());
    }
  }
  void Close(){table.close();}
};

void StrainStudy(Scorer& s) {
  SEP::Transport::ResonantCollision::Particle p;
  p.massKg=1.67262192369e-27;p.chargeC=1.602176634e-19;
  p.parallelMomentumKgMPerS=R::Parallel;p.perpendicularMomentumKgMPerS=R::Perpendicular;
  std::array<Real,2> previous{};
  for(unsigned i=0;i<4;++i) {
    const unsigned K=4u<<i;
    const double dt=R::T/(2*K);
    const auto result=A::MapMaterialHalfStep(p,A::MaterialFlow::IncompressibleExtension,R::A0,0,dt,299792458.);
    Require(result.status.ok(),result.status.message);
    s.Check(K,"strain_zero_provider_calls",result.providerEvaluations,1,0);
    s.Check(K,"strain_random_draws",result.randomDraws,0,0);
    // In this divergence-free extension S=a0/(1+a0 t). Integrating the
    // continuous gyrotropic equations gives p_parallel=p_parallel0/Brel
    // and p_perp=p_perp0 sqrt(Brel), Brel=1+a0 t. The local cubic defect
    // from freezing S at the midpoint and integrating (ln p,mu) with the
    // production core has an independent, pre-scored finite-K reference.
    const Real stretch=1+static_cast<Real>(R::A0)*dt;
    const std::array<Real,2> actual{{
      std::fabs(result.particle.parallelMomentumKgMPerS/(R::Parallel/stretch)-1),
      std::fabs(result.particle.perpendicularMomentumKgMPerS/(R::Perpendicular*std::sqrt(stretch))-1)}};
    for(unsigned c=0;c<2;++c) {
      const std::string component=c==0?"parallel":"perpendicular";
      // 64 binary64 unit roundoffs on the normalized component accommodate
      // the two midpoint maps and the final vector decode, as on L1-P.
      s.Check(K,component+"_strain_error",actual[c],R::RefinedError[i][c],64*Unit);
      // Retain the published K=4 endpoint values and all three temporal
      // orders from the frozen historical comparison. The latter tolerate
      // 0.01 in the order, as specified by FWE29 item 2.
      if(i==0)s.Check(K,component+"_historical_first_half_error",actual[c],R::MapError[i][c],64*Unit);
      if(i)s.Check(K,component+"_strain_order",std::log2(previous[c]/actual[c]),
                   std::log2(R::MapError[i-1][c]/R::MapError[i][c]),.01L);
    }
    previous=actual;
  }
}

Real Value(const Raw& rows,unsigned n,const std::string& key) {
  const auto& token=rows.at(n).at(key);
  char* end=nullptr;
  const Real value=std::strtold(token.c_str(),&end);
  Require(end!=token.c_str()&&*end==0&&std::isfinite(value),"invalid numerical readback "+key);
  return value;
}
// Independently add each binary64 increment with one bit per 2^-1074 unit
// position. This checks all 34 published 64-bit words, including historical
// carries that cannot be reconstructed by adding floating-point totals.
class Exact {
  std::bitset<34*64> bits;
public:
  void Add(double x) {
    Require(std::isfinite(x)&&x>=0,"negative/nonfinite escape");
    if(x==0)return;
    int exponent;
    const auto mantissa=static_cast<std::uint64_t>(std::ldexp(std::frexp(x,&exponent),53));
    for(int bit=0;bit<53;++bit)if((mantissa>>bit)&1) {
      int index=1074+exponent-53+bit;
      Require(index>=0,"unrepresentable subnormal exponent");
      while(bits.test(static_cast<std::size_t>(index)))bits.reset(index++);
      bits.set(index);
    }
  }
  std::string Hex() const {
    std::string value="0x";
    for(int index=static_cast<int>(bits.size())-4;index>=0;index-=4) {
      unsigned nibble=0;
      for(unsigned k=0;k<4;++k)if(bits[index+k])nibble|=1u<<k;
      value+="0123456789abcdef"[nibble];
    }
    return value;
  }
};
void DynamicChecks(const Raw& rows,Scorer& s) {
  std::map<std::string,Exact> historical;
  const char* increments[]={"escapeLow","escapeHigh","actionLow","actionHigh"};
  const char* accounts[]={"magneticLoExact","magneticHiExact","actionLoExact","actionHiExact"};
  for(unsigned n=0;n<8;++n) {
    for(unsigned h=0;h<4;++h) {
      const auto prefix=std::to_string(h)+"/";
      for(unsigned k=0;k<4;++k) {
        const auto key=prefix+accounts[k];
        auto& exact=historical[key];
        exact.Add(static_cast<double>(Value(rows,n,prefix+increments[k])));
        s.Check(n,key+"_all_bits_match",exact.Hex()==rows[n].at(key),1,0);
      }
      const Real bound=Value(rows,n,prefix+"wkbBound");
      for(const char* key:{"wkbRebuilt","wkbResidual"})
        s.Check(n,prefix+key,Value(rows,n,prefix+key),0,bound);
    }
    if(n%2==0)continue;
    const Real ep=Value(rows,n,"collisionEnergyBound"),mp=Value(rows,n,"collisionMomentumBound");
    const Real debit=n==1?R::Debit:0.,width=n==1?R::DebitBound:0.;
    const Real speed=Value(rows,n-1,"alfven");
    s.Check(n,"outerResidual",Value(rows,n,"outerResidual"),0,Value(rows,n,"outerBound"));
    // At fixed wave-frame energy one magnetic debit d raises plasma-frame
    // kinetic energy by 2d and parallel momentum by 2d/v_A (forward wave).
    // Each realized branch ledger must also satisfy the signed identities.
    const Real plus=Value(rows,n,"collisionWavePlus"),minus=Value(rows,n,"collisionWaveMinus");
    const Real energy=Value(rows,n,"collisionEnergy"),momentum=Value(rows,n,"collisionMomentum");
    s.Check(n,"collisionWavePlus",plus,-debit,width);
    s.Check(n,"collisionWaveMinus",minus,0,0);
    s.Check(n,"collisionEnergy",energy,2*debit,2*width+ep);
    s.Check(n,"collisionMomentum",momentum,2*debit/speed,2*width/speed+mp);
    s.Check(n,"closed_collision_energy",energy,-2*(plus+minus),ep);
    s.Check(n,"closed_collision_pseudomomentum",momentum,-2*(plus-minus)/speed,mp);
  }
}
}
int RunFwe29L1X(const std::string& directory) {
  Scorer s(directory+"/FWE29-L1-X.csv");
  StrainStudy(s);
  std::istringstream input(R::Inputs);
  std::ostringstream output;
  if(RunChronologyL1X(input,output)!=0)throw std::runtime_error("L1-X trajectory refused");
  Raw rows;
  std::istringstream data(output.str());
  std::ofstream raw(directory+"/FWE29-L1-X-readback.csv");
  raw.exceptions(std::ios::badbit|std::ios::failbit);
  raw<<"half,field,raw_value\n";
  unsigned n;std::string key,value;
  while(data>>n>>key>>value) {
    Require(n<rows.size()&&rows[n].emplace(key,value).second,"repeated or invalid trajectory record "+key);
    raw<<n<<','<<key<<','<<value<<'\n';
  }
  Require(data.eof(),"malformed trajectory readback");
  raw.close();
  for(const auto& row:R::Checks)s.Check(row.half,row.key,Value(rows,row.half,row.key),row.value,row.bound);
  DynamicChecks(rows,s);
  s.Close();
  std::cout<<"PASS FWE29 L1-X strain and eight material half steps\n";
  return 0;
}
