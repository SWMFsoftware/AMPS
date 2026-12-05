// Export the stationary candidate in its two invariant primed energies.
// The independent verifier builds the physical population and evolves it
// from the exported rates. No native admission or PIC state is modified.
#include "sep_two_frame_energy_grid.h"
#include "solar_orbiter_grid_shell.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace G=SEP::Turbulence::EnergyGrid;
namespace R=SEP::Turbulence::LegacyRates;
namespace T=SEP::Transport;
namespace {
void Check(bool condition,const char* name) {if (!condition) throw std::runtime_error(name);}
G::Waves NominalWaves() {
  // Exactly the two signed B6 magnetic reservoirs. Positive physical bins
  // carry clipped integrals of the continuous S(k), with no guard-bin seed.
  G::Waves w{};
  for (std::size_t j=0;j<w[0].size();++j) {
    const long double fraction=R::SupportedSlabBand(static_cast<int>(j)).shapeIntegralPerM/
        R::SupportedSlabBand(-1).shapeIntegralPerM;
    w[0][j]=.75L*fraction; w[1][j]=.25L*fraction;
  }
  return w;
}
long double MeasuredRate(const G::Graph& graph,const G::Waves& waves,std::size_t node) {
  long double sum=0;
  for (auto id:graph.incident[node]) {
    const auto& link=graph.links[id];
    sum+=link.conductancePerJ/graph.nodes[node].measure*waves[link.branch>0 ? 0 : 1][link.bin];
  }
  return sum;
}
void SelfTest(const R::Background& b) {
  // The directed physical phase is an off-centre, arbitrary initial point
  // in the wave-energy chart. It must survive construction bit-for-bit.
  const long double y=.50054321L,z=.53445678L;
  G::Graph g;
  auto status=G::Build(b,1e15,192,y,z,&g);
  Check(status.ok(),status.message.c_str());
  Check(g.nodes[g.anchor].plus==y && g.nodes[g.anchor].minus==z &&
        g.nodes[g.anchor].i==0 && g.nodes[g.anchor].j==0,"arbitrary exact graph anchor");
  const auto size=g.nodes.size();
  Check(!G::Build(b,1e15,192,.3L,.7L,&g).ok() && g.nodes.size()==size && g.nodes[g.anchor].plus==y,
        "unphysical anchor replaced the graph");
  const auto waves=NominalWaves();
  long double maxW=0;
  for (const auto& branch:waves) for (auto energy:branch) maxW=std::max(maxW,(long double)energy);
  for (std::size_t id=0;id<g.nodes.size();++id)
    Check(MeasuredRate(g,waves,id)<=g.unitRateCeiling*maxW,"graph-wide finite rate bound");
  const long double lambda=MeasuredRate(g,waves,g.anchor);
  Check(lambda>0,"initial graph hazard");
  G::Particle marker(T::KeyedRandomStream(20220831,1,9,0));
  marker.node=g.anchor; marker.weight=1e13; marker.depth=lambda;
  G::Batch cut; cut.waves=waves; cut.particles.push_back(marker);
  status=G::Advance(g,1,false,&cut);
  Check(status.ok() && cut.events==0 && cut.particles[0].due && cut.particles[0].depth==0 &&
        cut.particles[0].stream.SaveState().integerState==marker.stream.SaveState().integerState,
        "right-endpoint graph clock and keyed stream");
  // This entire one-second interval is a right-censored residence with zero
  // realized work. Decode each possible destination to check its conditional
  // power independently of the sampler's stored link payments.
  std::array<long double,2> expected{}, unsignedWork{};
  const auto& start=g.nodes[g.anchor];
  for (auto id:g.incident[g.anchor]) {
    const auto& edge=g.links[id];
    const auto& end=g.nodes[edge.left==g.anchor ? edge.right : edge.left];
    const int side=edge.branch>0 ? 0 : 1;
    const auto delta=(end.plus-start.plus)+(end.minus-start.minus);
    const auto bill=-marker.weight*g.protonMass*g.v0*g.v0*delta/(4*g.gammaA);
    const auto term=edge.conductancePerJ*waves[side][edge.bin]/start.measure*bill;
    expected[side]+=term;
    unsignedWork[side]+=std::abs(term);
  }
  for (unsigned side=0;side<2;++side)
    Check(std::abs(expected[side])>1.e-6L*unsignedWork[side] &&
          std::abs(expected[side]-cut.expectedMagneticGivenResidence[side])<1.e-14L*unsignedWork[side],
          "independent per-branch censored magnetic power");
  auto dormant=cut;
  for (auto& branch:dormant.waves) branch.fill(0);
  Check(G::Advance(g,10,false,&dormant).ok() && dormant.events==0 && dormant.particles[0].due &&
        dormant.particles[0].stream.SaveState().integerState==marker.stream.SaveState().integerState,
        "zero outgoing rates consumed a due clock");
  std::cout<<"PASS SO common energy graph and clock\n";
  bool growth=false,damping=false,refusal=false,plus=false,minus=false;
  for (int seed=1;seed<=128 && !(growth && damping && refusal && plus && minus);++seed) {
    auto live=cut;
    live.particles[0].stream=T::KeyedRandomStream(seed,1,9,0);
    auto frozen=live;
    status=G::Advance(g,1e-5L,false,&live);
    Check(status.ok(),status.message.c_str());
    Check(G::Advance(g,1e-5L,true,&frozen).ok() && frozen.waves==waves && live.events==1 &&
          frozen.events==1 && live.magnetic==frozen.magnetic && live.parallelImpulse==frozen.parallelImpulse,
          "shared-snapshot graph live/frozen mark");
    // In the independent energy readback a + mark holds Y+ exactly, and
    // a − mark holds Y− exactly. Pay −w ΔK/2 to ONE bin and verify actual
    // magnetic readback separately from the internal payment accumulator.
    const auto& end=g.nodes[live.particles[0].node];
    const int branch=end.plus==y ? 1 : -1;
    Check((end.plus==y)!=(end.minus==z),"firing frame is not uniquely invariant");
    const long double deltaK=marker.weight*g.protonMass*g.v0*g.v0*((end.plus-y)+(end.minus-z))/(2*g.gammaA);
    Check(std::abs(live.kineticJ/deltaK-1)<1e-14L &&
          std::abs(live.parallelImpulse*g.alfven/(branch*deltaK)-1)<1e-14L,"plasma energy/impulse identity");
    unsigned paid=0;
    for (std::size_t side=0;side<waves.size();++side) for (std::size_t j=0;j<waves[side].size();++j) {
      if (live.magnetic[side][j]==0) {Check(live.waves[side][j]==waves[side][j],"unpaid bin changed"); continue;}
      ++paid;
      Check((side==0)==(branch>0) && std::abs(2*live.magnetic[side][j]/deltaK+1)<1e-14L &&
            std::abs((static_cast<long double>(live.waves[side][j])-waves[side][j])+deltaK/2)<
                  4*std::numeric_limits<double>::epsilon()*waves[side][j],"wrong spectral bin payment");
    }
    Check(paid==1,"a mark must pay once");
    plus|=branch>0;minus|=branch<0;growth|=deltaK<0;damping|=deltaK>0;
    if (deltaK>0) {
      auto overdraw=cut;
      overdraw.particles[0].stream=T::KeyedRandomStream(seed,1,9,0);
      overdraw.particles[0].weight=1e28;
      const auto rng=overdraw.particles[0].stream.SaveState().integerState;
      status=G::Advance(g,1e-5L,false,&overdraw);
      Check(status.code==T::StatusCode::OutOfDomain && overdraw.waves==waves &&
            overdraw.particles[0].node==g.anchor && overdraw.particles[0].due && overdraw.events==0 &&
            overdraw.particles[0].stream.SaveState().integerState==rng,"infeasible debit escaped atomic batch");
      refusal=true;
    }
  }
  Check(growth && damping && refusal && plus && minus,"both signs, frames and atomic refusal required");
  auto one=cut;
  one.waves[1].fill(0);
  Check(G::Advance(g,1e-5L,true,&one).ok() && one.events==1 &&
        g.nodes[one.particles[0].node].plus==y,"single-branch fixed orbit");
  bool barrier=false;
  for (const auto& link:g.links) if (link.lastTraversed>link.firstTraversed) {
    auto hole=cut;
    hole.waves[link.branch>0 ? 0 : 1][link.firstTraversed]=0;
    const auto old=hole.waves;
    status=G::Advance(g,1,true,&hole);
    Check(status.code==T::StatusCode::UnsupportedConfiguration && old==hole.waves &&
          hole.particles[0].node==g.anchor && hole.particles[0].due,"powered mark crossed an exact spectral hole");
    barrier=true;break;
  }
  Check(barrier,"missing mixed-power gap witness");
  // Reversing the field and mirroring the particle swaps Y+ with Y−
  // and the branches' initial spectra. The local magnetic power and
  // material phase space then have identical marked escape rates.
  G::Graph mirror;
  status=G::Build(b,1e15,192,z,y,&mirror);
  Check(status.ok(),status.message.c_str());
  auto reversed=waves;
  std::swap(reversed[0],reversed[1]);
  Check(std::abs(MeasuredRate(mirror,reversed,mirror.anchor)/lambda-1)<1e-12L,
        "field-relative branch reversal");
  // Take the backward power to a small strictly positive value. All
  // marks and the global bound remain finite. Its contribution scales
  // linearly while the forward rate stays exactly that of its own orbit.
  auto weak=waves;
  constexpr long double fraction=1e-6L;
  for (auto& w:weak[1]) w*=fraction;
  auto backwardOnly=waves;
  backwardOnly[0].fill(0);
  const auto singleRate=MeasuredRate(g,one.waves,g.anchor);
  const auto weakContribution=fraction*MeasuredRate(g,backwardOnly,g.anchor);
  Check(weakContribution>0 && std::abs(MeasuredRate(g,weak,g.anchor)-singleRate-weakContribution)<
        1e-12L*weakContribution+4e-18L*singleRate,"weak second branch limit");
  const long double speedRatio=g.v0/b.lightSpeedMPerS, s=speedRatio*speedRatio;
  const auto ga2=g.gammaA*g.gammaA;
  const auto center=(2*ga2-1)*y+2*std::pow(g.gammaA*g.alfven/g.v0,2);
  const auto span=2*ga2*g.alfven/g.v0*std::sqrt(y*(2+s*y));
  const auto omega=b.protonChargeC*(long double)b.magneticFieldT/b.protonMassKg;
  const auto wallOffset=2*ga2*g.gammaA*g.alfven*omega/(g.v0*g.v0)/R::SupportedSlabBand(-1).highPerM;
  // At either gap edge only the outward pitch link can conduct.
  // One representable step into the passive gap must turn *all* marks
  // of that branch off. A physical collinear limit (|pitch|=1) lies
  // on a different boundary: one step inside is a permissible anchor
  // and no mark may exit the mass shell. These are controlled inputs in
  // plasma SI units, defined through the same declared energy variables.
  for (int sign : {-1,1}) {
    const long double w=center+sign*wallOffset;
    for (int side : {-1,0,1}) {
      const long double position=side==0 ? w : std::nextafter(w,w+sign*side);
      G::Graph boundary;
      status=G::Build(b,1e15,192,y,position,&boundary);
      Check(status.ok(),status.message.c_str());
      bool conducting=false;
      for (auto id:boundary.incident[boundary.anchor]) {
        const auto& link=boundary.links[id];
        if (link.branch<0) continue;
        const auto other=link.left==boundary.anchor ? link.right : link.left;
        Check(sign*(boundary.nodes[other].minus-position)>0,"mark crosses physical gap wall");
        conducting=true;
      }
      Check(conducting==(side>=0),"gap-wall one-sided rate");
    }
    const long double edge=center+sign*span;
    const long double interior=std::nextafter(edge,center);
    G::Graph collinear;
    status=G::Build(b,1e15,192,y,interior,&collinear);
    Check(status.ok() && collinear.nodes[collinear.anchor].minus==interior,
          "physical mass-shell boundary displaced initial phase");
  }
  std::cout<<"PASS SO common energy work and rollback\n";
  // Start at the old off-grid process's attracting two-knot intersection
  // (independently solved at 80 digits). Every new transition spans one
  // fixed h in one coordinate. h, its finite rate bound and graph size
  // cannot shrink or grow in response to successive branch changes.
  const long double yi=.509140671155267391916797890782260L, zi=.5585706223695825L;
  G::Graph crossing;
  status=G::Build(b,1e15,256,yi,zi,&crossing);
  Check(status.ok(),status.message.c_str());
  unsigned visits=0;
  for (auto id:crossing.incident[crossing.anchor]) {
    const auto& e=crossing.links[id];
    const auto& left=crossing.nodes[e.left];const auto& right=crossing.nodes[e.right];
    Check(right.i-left.i==(e.branch<0) && right.j-left.j==(e.branch>0) &&
          MeasuredRate(crossing,waves,e.right)<=crossing.unitRateCeiling*maxW,
          "unbounded intersection jump or phase-dependent node insertion");
    ++visits;
  }
  G::Batch path;path.waves=waves;marker.node=crossing.anchor;marker.depth=0;marker.due=true;
  path.particles.push_back(marker);
  status=G::Advance(crossing,100,true,&path);
  Check(visits>0 && status.ok() && path.events>=1,"100 s path from attracting intersection");
  std::cout<<"PASS SO common energy intersection\n";
}
}

int main(int argc,char** argv) {
  try {
    SEP::Turbulence::LegacyRates::Background plasma;
    if (!(std::cin>>plasma.magneticFieldT>>plasma.massDensityKgPerM3>>plasma.protonMassKg>>
          plasma.protonChargeC>>plasma.permeability>>plasma.lightSpeedMPerS))
      throw std::invalid_argument("missing SI plasma packet");
    if (argc==2 && std::string(argv[1])=="--shell") return RunCommonGridShell(plasma);
    if (argc==2 && std::string(argv[1])=="--self-test") {SelfTest(plasma);return 0;}
    const bool ensemble=argc==5 && std::string(argv[1])=="--ensemble";
    if (argc!=4 && !ensemble) throw std::invalid_argument("usage: common-grid [--ensemble] N YPLUS_ANCHOR YMINUS_ANCHOR < b9-packet");
    const int arg=ensemble ? 2 : 1;
    const int n=std::stoi(argv[arg]);
    const long double y=std::stold(argv[arg+1]),z=std::stold(argv[arg+2]);
    G::Graph g;
    // B6/B11 controlled volume [m³]. The general candidate kernel takes
    // volume as an input. This probe uses the signed stationary deck.
    const auto status=G::Build(plasma,1e15,n,y,z,&g);
    if (!status.ok()) throw std::runtime_error(status.message);
    if (ensemble) {
      // Freeze BOTH reservoirs throughout the cohort. Starting from the same
      // exact anchor but using disjoint particle RNG identities gives 32,768
      // independent realizations of one 100 s transition law. Publish only
      // the full cohort to the independently evaluated marginal CDFs.
      constexpr unsigned count=32768, seed=20261204;
      G::Batch batch;
      batch.waves=NominalWaves();
      batch.particles.reserve(count);
      for (unsigned id=0;id<count;++id) {
        G::Particle particle(T::KeyedRandomStream(seed,id+1,9,0));
        particle.node=g.anchor;
        batch.particles.push_back(particle);
      }
      const auto run=G::Advance(g,100,true,&batch);
      if (!run.ok()) throw std::runtime_error(run.message);
      std::vector<unsigned> histogram(g.nodes.size());
      for (const auto& particle:batch.particles) ++histogram[particle.node];
      std::cout<<"ENSEMBLE 1 "<<count<<" 100 "<<seed<<" "<<batch.events<<"\n";
      for (std::size_t id=0;id<histogram.size();++id) if (histogram[id])
        std::cout<<"COUNT "<<g.nodes[id].i<<" "<<g.nodes[id].j<<" "<<histogram[id]<<"\n";
      return 0;
    }
    std::cout<<std::setprecision(std::numeric_limits<long double>::max_digits10)
        <<"GRAPH 1 "<<n<<" "<<g.width<<" "<<g.v0<<" "<<g.anchor<<" "<<g.nodes.size()<<" "
        <<g.links.size()<<" "<<g.unitRateCeiling<<"\n";
    for (std::size_t id=0;id<g.nodes.size();++id) {
      const auto& v=g.nodes[id];
      std::cout<<"STATE "<<id<<" "<<v.i<<" "<<v.j<<" "<<v.plus<<" "<<v.minus<<" "<<v.measure<<"\n";
    }
    for (const auto& e:g.links) std::cout<<"LINK "<<e.left<<" "<<e.right<<" "<<e.branch<<" "<<e.bin<<" "
        <<e.conductancePerJ<<" "<<e.magneticJ<<" "<<e.impulse<<"\n";
  } catch (const std::exception& e) {std::cerr<<e.what()<<"\n";return 1;}
}
