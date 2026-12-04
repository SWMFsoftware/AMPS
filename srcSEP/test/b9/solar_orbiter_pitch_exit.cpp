// Measure the actual off-grid jump builder on a constant wave-frame
// diffusivity witness. Each row printed below is a pair of transitions
// from a physical phase point on the regular grid or at the tagged start.
#include "sep_b9_legacy_exchange.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace E=SEP::Turbulence::LegacyExchange;
namespace R=SEP::Turbulence::LegacyRates;

namespace {
using Scalar=long double;
constexpr Scalar X0=.413L;                // start in normalized pitch x
constexpr Scalar D0=1e-5L;               // target wave-frame D' [s^-1]
constexpr Scalar Volume=1e15L;            // physical cell [m^3]

void Require(bool ok,const char* message) {
  if (!ok) throw std::runtime_error(message);
}

void Emit(const R::Background& b,int n) {
  E::Frame frame;
  Require(E::PrepareFrame(b,1,1,&frame).ok(),"invalid plasma");
  const Scalar c=b.lightSpeedMPerS,m=b.protonMassKg,v=2e6L;
  const Scalar gammaPrime=1/std::sqrt(1-v*v/(c*c)),p=m*gammaPrime*v;
  const Scalar vA=b.magneticFieldT/std::sqrt(Scalar(b.permeability)*b.massDensityKgPerM3);
  const Scalar gammaA=1/std::sqrt(1-vA*vA/(c*c));
  const Scalar a=gammaA*b.protonChargeC*b.magneticFieldT/p;
  // One resolved physical bin covers mu=0.4..0.8. This diagnostic supplies
  // a custom spectral grid so no physical bin interface cuts the constant-D'
  // interval. Values outside this support integrate to zero in every bin.
  // Round k only at the shape interface, whose public input uses binary64.
  const double low=static_cast<double>(a/.8L),high=static_cast<double>(a/.4L);
  E::ResolvedShape::Edges edges{};
  edges[0]=low/2;
  for (std::size_t j=1;j<edges.size();++j) edges[j]=high*(1+j/128.0);
  std::shared_ptr<const E::ResolvedShape> support;
  Require(E::ResolvedShape::Prepare(edges,{low,high},{1,1},&support).ok(),"invalid physical band");
  const double spacing=static_cast<double>((a/low-a/high)/(n-.25L));
  E::PitchMesh mesh;
  Require(E::BuildPitchMesh(frame,p,spacing,&mesh,support.get()).ok(),"invalid physical mesh");
  std::vector<Scalar> nodes;
  for (std::size_t j=0;j<mesh.linkBin.size();++j) {
    if (mesh.pitch[j]<=0 || mesh.linkBin[j]!=0) continue;
    if (nodes.empty()) nodes.push_back(mesh.pitch[j]);
    nodes.push_back(mesh.pitch[j+1]);
  }
  Require(nodes.size()==static_cast<std::size_t>(n+1),"wrong number of powered pitch links");
  const Scalar width=nodes.back()-nodes.front();
  const Scalar injected=nodes.front()+X0*width;
  const auto right=std::lower_bound(nodes.begin(),nodes.end(),injected);
  Require(right!=nodes.begin() && right!=nodes.end() && *right!=injected,"missing off-grid start");

  // For k=a/|mu_face| choose S(k)=k0/[k(1-(a/k)^2)] throughout the
  // scored sublink faces. Knots put the desired values at their exact
  // sampling locations, including the two one-use links from the off-grid
  // state. The actual represented shape between knots is piecewise linear.
  const Scalar k0=low;
  std::vector<double> knots{low,high};
  for (int i=0;i<n;++i) knots.push_back(static_cast<double>(2*a/(nodes[i]+nodes[i+1])));
  knots.push_back(static_cast<double>(2*a/(*(right-1)+injected)));
  knots.push_back(static_cast<double>(2*a/(*right+injected)));
  std::sort(knots.begin(),knots.end());
  std::vector<double> values;
  for (double k:knots) values.push_back(static_cast<double>((k0/k)/(1-(a/k)*(a/k))));
  Scalar area=0;
  for (std::size_t i=1;i<knots.size();++i)
    area+=(Scalar(knots[i])-knots[i-1])*(Scalar(values[i])+values[i-1])/2;
  E::FrozenWaves waves;
  waves.volumeM3=Volume;
  waves.resolved=true;
  Require(E::ResolvedShape::Prepare(edges,knots,values,&waves.shape).ok(),"invalid constant-D shape");
  // For equal harmonics D'=C (1-mu^2) k' W', with
  // C=pi |q|B/(2 gamma' m rho vA^2), k'=k/gammaA and
  // W'=(E_B/V) S/(gammaA integral_bin S dk). Therefore
  // E_B/V=D0 gammaA^2 integral_bin S dk/(C k0), in magnetic J/m^3.
  // Compute the normalization from the supplied knot coordinates directly.
  const Scalar C=std::acos(-1.0L)*b.protonChargeC*b.magneticFieldT/
      (2*gammaPrime*m*b.massDensityKgPerM3*vA*vA);
  waves.magneticJ[0]=static_cast<double>(Volume*D0*gammaA*gammaA*area/(C*k0));
  for (int i=1;i<=n;++i) {
    // Index n is the unique off-grid state; x=0 and 1 are absorbing only
    // for this first-hitting observable. No production wall is changed.
    const Scalar x=i==n ? injected : nodes[i];
    E::BranchJumps jumps;
    Require(E::OutgoingSlabJumps(frame,p,x,spacing,waves,&jumps).ok(),"compiled outgoing row refused");
    std::cout<<n<<" "<<i;
    for (const auto& jump:{jumps.left,jumps.right}) {
      const auto dest=std::lower_bound(nodes.begin(),nodes.end(),jump.destinationPitch);
      Require(dest!=nodes.end() && *dest==jump.destinationPitch && jump.magneticBin==0,
              "compiled edge or magnetic bin mismatch");
      // The builder returns rates in plasma time. Divide by
      // g(mu)=E'/E=1/[gammaA(1+vA v' mu/c^2)] to get the wave-clock
      // chain, then scale by width^2/D0 for dimensionless diffusion time.
      const Scalar hostToWave=1/(gammaA*(1+vA*v*x/(c*c)));
      const Scalar rate=jump.hostRatePerS/hostToWave*width*width/D0;
      Require(rate>0 && std::isfinite(rate),"invalid compiled transition");
      std::cout<<" "<<(dest-nodes.begin())<<" "<<rate;
    }
    std::cout<<"\n";
  }
}
} // namespace

int main() {
  try {
    R::Background b;
    Require(bool(std::cin>>b.magneticFieldT>>b.massDensityKgPerM3>>b.protonMassKg
                       >>b.protonChargeC>>b.permeability>>b.lightSpeedMPerS),"missing plasma packet");
    std::cout<<std::setprecision(19);
    for (int n:{16,32,64,128}) Emit(b,n);
  } catch (const std::exception& error) {
    std::cerr<<error.what()<<"\n";
    return 1;
  }
}
