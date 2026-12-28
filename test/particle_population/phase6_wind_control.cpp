// Local checks for the fixed C16 owner mask and the rebased OFF tape.
// No generated model, MPI state, production observations or solver calls.
#include "particle_population/population_wind_audit.h"
#include "particle_population/population_charge_merge.h"
#include "../../srcMoonPlasma/lunar_wind_parameters.h"
#include <iostream>
#include <random>

namespace P=PIC::ParticlePopulation;
namespace W=P::Wind;
namespace {
using Leaves=std::vector<W::TraceGrid::Leaf>;
constexpr double radius=1737.4/3396.; // km divided by solver length in km
unsigned checks=0;
void check(bool valid,const char* why) {
  if(!valid) throw std::runtime_error(why);
  ++checks;
}

// Build the C16 hierarchy by refining the central eight coarse cells
// per axis. No AMPS owner enumeration or selection predicate is shared.
Leaves mesh() {
  Leaves result;
  for(int z=0;z<16;++z) for(int y=0;y<16;++y) for(int x=0;x<16;++x) {
    if(std::min({x,y,z})>=4 && std::max({x,y,z})<12) {
      for(int c=0;c<8;++c)
        result.push_back({{2*x+(c&1),2*y+((c>>1)&1),2*z+(c>>2)},1});
    } else result.push_back({{2*x,2*y,2*z},2});
  }
  return result;
}

void refuses(double r,const Leaves& leaves) {
  bool rejected=false;
  try { W::SphereMask mask(r,leaves); }
  catch(const std::invalid_argument&) {rejected=true;}
  catch(const std::runtime_error&) {rejected=true;}
  check(rejected,"malformed sphere geometry admitted");
}

void masks(const W::SphereMask& mask,const Leaves& leaves) {
  unsigned allowed=0;
  for(unsigned i=0;i<16;++i) for(unsigned j=0;j<16;++j) for(unsigned k=0;k<16;++k) {
    const bool selected=i<2 || (i<12 && (j<2 || j>=14 || k<2 || k>=14));
    check(mask.Allows({0,i,j,k})==selected,"incorrect coarse mask");
    allowed+=selected;
  }
  check(allowed==1632 && !mask.Allows({0,16,0,0}),"mask extent");
  for(const auto& leaf:leaves) if(leaf.width==1) {
    const auto& q=leaf.lower;
    check(!mask.Allows({1,unsigned(q[0]),unsigned(q[1]),unsigned(q[2])}),"fine edit");
  }
  check(!mask.Allows({1,0,0,0}),"unrecognized fine index");
  refuses(0,leaves);
  refuses(1.-.125,leaves); // contact CIC can touch the patch boundary
  auto broken=leaves;
  broken.pop_back();
  refuses(radius,broken);
  broken.push_back(broken.front());
  refuses(radius,broken);
  broken.back()=leaves.back();
  broken.front().width=1;
  refuses(radius,broken);
}

void edits(const W::SphereMask& mask) {
  P::Policy policy;
  policy.backend=P::Backend::PhaseSpace;
  policy.baseParticlesPerCell=27;
  policy.mergeMethod=P::MergeMethod::ChargeDiagonal;
  policy.mergeOld=16;
  policy.mergeNew=15;
  policy.mergeTries=3;
  policy.mergeRatioMax=4;
  P::OwnerRequest request;
  request.mode=P::OwnerMode::IsolatedCommit;
  request.step={1,1,1,0};
  P::SelectionContext g;
  g.ion=1;
  g.electron=0;
  g.origin.fill(2);
  g.centralPatch=true;
  g.halfWidth=1;
  g.coarseWidth=.25;
  g.windX=-.1;
  W::Planner live(policy,g,request,8301,true,&mask);
  W::Planner original(policy,g,request,8301,true);
  W::Planner baseline(policy,g,request,8301,false,&mask);
  check(live.SupportsSphere(radius) && !live.SupportsSphere(radius/2) &&
        !original.SupportsSphere(radius) && !baseline.SupportsSphere(radius),"scope guard");
  // Exercise the real charge-diagonal kernel on a warm exterior sample.
  // A just-arrived marker reusing the first slot must remain untouched.
  std::mt19937_64 generator(8301);
  auto draw=[&] {return double(generator()>>11)*0x1p-53;};
  P::Work ions;
  for(unsigned n=1;n<=65;++n)
    ions.push_back({n,{.25+.25*draw(),2+.25*draw(),1.5+.25*draw()},
                    {-.11+.02*draw(),.02*draw()-.01,.02*draw()-.01},1.,1,n==1});
  P::CellView site{{0,1,8,6},{.25,2.,1.5},{.5,2.25,1.75},1.,1.,ions.data(),ions.size()};
  const auto plan=live(site,1);
  const auto reference=original(site,1);
  check(!plan.edits.empty() && plan.before==64 && plan.edits.size()==reference.edits.size() &&
        live.draws()==original.draws() && live.changed.at(0).expected==original.changed.at(0).expected &&
        live.changed.at(0).expected.at(0)==1.,"outer edit or protected arrival");
  const auto draws=live.draws();
  // The first excluded downstream layer must not even draw a tuple.
  ++site.cell.i;
  site.low[0]+=.25;
  site.high[0]+=.25;
  for(auto& ion:ions) ion.x[0]+=.25;
  const auto skipped=live(site,1);
  check(skipped.edits.empty() && skipped.before==64 && skipped.afterMerge==64 &&
        live.draws()==draws,"protected layer edited");
}

void energyResolution() {
  // A perfectly symmetric one-dimensional beam has peculiar energy
  // proportional to a^2 and raw energy proportional to 1+a^2. At
  // a=2^-27 the trace is unresolved. At a=2^-25 it passes the energy
  // check but has two exactly constant axes, so QR must still refuse.
  // Verify both outcomes after changing the velocity unit by 2^20.
  P::CellView cell;
  cell.high.fill(1.);
  std::mt19937 generator(604);
  auto draw=[&](){return std::ldexp(double(generator()),-32);};
  for(const double unit: {0x1p-20,1.,0x1p20}) {
    P::Work group(16);
    for(unsigned i=0;i<group.size();++i) {
      auto& p=group[i];
      p.species=1;
      p.w=1.;
      p.key=i+1;
      for(auto& x:p.x) x=draw();
    }
    for(const double a:{0x1p-27,0x1p-25}) {
      for(unsigned i=0;i<group.size();++i) group[i].v={unit*(1+(i%2 ? a : -a)),0.,0.};
      const auto r=P::SolveChargeDiagonalWeights(group,cell,4.*16/15);
      check(r.weights.empty() && r.error==(a<0x1p-26 ?
            "unresolved thermal energy" : "singular charge constraint"),"thermal threshold");
    }
    // For a full-rank distribution the same small spread is resolvable
    // near rest. Require actual valid eliminations in both resolved cases.
    // A ratio-limited chord can be infeasible for an individual tuple.
    unsigned nearRest=0,drifting=0;
    for(int trial=0;trial<32;++trial) {
      for(auto& p:group) for(auto& v:p.v) v=unit*0x1p-32*(draw()-.5);
      nearRest+=bool(P::SolveChargeDiagonalWeights(group,cell,4.*16/15));
      for(auto& p:group) p.v[0]+=unit;
      const auto cold=P::SolveChargeDiagonalWeights(group,cell,4.*16/15);
      check(cold.error=="unresolved thermal energy" && cold.weights.empty(),"cold beam changed");
      for(auto& p:group) for(auto& v:p.v) v=unit*(1+0x1p-20*(draw()-.5));
      drifting+=bool(P::SolveChargeDiagonalWeights(group,cell,4.*16/15));
    }
    check(nearRest && drifting,"resolved groups inactive");
  }
}

void window(int start,int end,bool valid) {
  namespace Input=AMPS::Input;
  Input::Document document;
  const std::string body="#begin lunar_wind: setup\nbody = on\nsteps = 600\n"
      "population_observer_start_state = "+std::to_string(start)+
      "\npopulation_observer_steps = "+std::to_string(end)+"\n#end lunar_wind\n";
  check(Input::ParseText(body,"test.in",".",&document).ok(),"window input syntax");
  MoonPlasma::Parameters parameters;
  check(MoonPlasma::ParseParameters(document.root.blocks.at(0),parameters).ok()==valid,
        "sphere observation clock");
}
}

int main() {
  try {
    const auto leaves=mesh();
    const W::SphereMask mask(radius,leaves);
    masks(mask,leaves);
    edits(mask);
    energyResolution();
    window(400,401,true);
    window(0,2,true);
    window(400,400,false);
    window(400,0,false);
    window(400,601,false);
    window(-1,401,false);
    std::cout<<"PASS Phase 6 C16 sphere controls checks="<<checks<<'\n';
    return 0;
  } catch(const std::exception& error) {
    std::cerr<<"FAIL "<<error.what()<<'\n';
    return 1;
  }
}
