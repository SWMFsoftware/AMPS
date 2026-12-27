// Local tests of the production wind planner, census and signed error
// monitor. They cannot establish that a solver sees the committed marker
// generation. That requires the linked native and composite field tests.
#include "particle_population/population_wind_audit.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>

namespace P=PIC::ParticlePopulation;
namespace W=P::Wind;
namespace {
int checks=0;
void check(bool valid,const char* message) {
  if(!valid) throw std::runtime_error(message);
  ++checks;
}
template<class F> void rejects(F operation) {
  bool failed=false;
  try {operation();} catch(const std::exception&) {failed=true;}
  check(failed,"invalid edit escaped the audit");
}

P::Policy policy() {
  P::Policy p;
  p.backend=P::Backend::PhaseSpace;
  p.baseParticlesPerCell=27;
  p.mergeMethod=P::MergeMethod::ChargeDiagonal;
  p.mergeOld=16;
  p.mergeNew=15;
  p.mergeTries=3;
  p.mergeRatioMax=4;
  return p;
}
P::SelectionContext geometry() {
  P::SelectionContext g;
  g.electron=0;
  g.ion=1;
  g.centralPatch=true;
  g.halfWidth=1;
  g.origin.fill(2);
  g.coarseWidth=.25;
  g.windX=-.1;
  return g;
}
P::OwnerRequest request() {
  P::OwnerRequest req;
  req.step={1,1,1,0};
  req.mode=P::OwnerMode::IsolatedCommit;
  return req;
}

// Evaluate every site on the coarse lattice except the 8^3 covered cells.
// Compare the analytical layer counts to both the live selector and the
// separate OFF census. Synthetic 41+1 cases test the first trigger and
// protection of one freshly delivered ion. No artificial velocity draws
// are needed here. A cold unidirectional beam has zero thermal rows and
// cannot furnish a full-rank 14-row solve, so every triggered group must
// refuse without editing the original tuple.
void masks(bool combined) {
  auto p=policy();
  if(combined) p.scope=P::Scope::DownstreamLateralCoarse;
  W::Planner on(p,geometry(),request(),8301,true);
  W::Planner off(p,geometry(),request(),8301,false);
  unsigned selected=0;
  for(unsigned i=0;i<16;++i) for(unsigned j=0;j<16;++j) for(unsigned k=0;k<16;++k) {
    if(i>=4 && i<12 && j>=4 && j<12 && k>=4 && k<12) continue;
    const P::Vec low{i*.25,j*.25,k*.25},high{low[0]+.25,low[1]+.25,low[2]+.25};
    const P::Vec site{low[0]+.125,low[1]+.125,low[2]+.125};
    P::Work cold;
    for(unsigned n=1;n<=42;++n) cold.push_back({n,site,{-.1,0,0},1.,1,n==42});
    const P::CellView cell{{0,i,j,k},low,high,1.,1.,cold.data(),cold.size()};
    const auto trial=on(cell,1);
    check(trial.before==41 && trial.edits.empty() && trial.error.empty(),"cold edit or arrival failure");
    const bool applies=i<2 || (combined && i<12 && (j<2 || j>=14 || k<2 || k>=14));
    selected+=applies;
    check(applies==!trial.refusals.empty(),"incorrect C16 mask");
    off.Census(i,low,high,42,41);
  }
  check(selected==(combined?1632:512),"C16 mask size");
  for(unsigned row=0;row<on.layers.size();++row) {
    const auto x=row%16;
    const auto count=row<16 ? (x<2?256u:0u) : (x>=2 && x<12?112u:0u);
    const auto& a=on.layers[row];
    const auto& b=off.layers[row];
    check(a[W::Cells]==count && a[W::Before]==42*count && a[W::Arrivals]==count &&
          a[W::After]==42*count && a[W::Idle]==a[W::Triggered],"wrong geometric census");
    check(a[W::Selected]==b[W::Selected] && b[W::Idle]==0 &&
          b[W::Triggered]==a[W::Triggered] && !b[W::Active],"OFF trigger accounting");
  }
  check(!off.draws() && on.draws() && on.changed.empty(),"unwanted OFF draws or cold edits");
}

// The position factors are written as distances to opposite faces here,
// unlike the audit's powers of (1-xi) and xi. Compare the streamed signed
// increment against an independent long-double integral. A second trial
// moves weight between two unconnected positions, conserving total charge
// exactly in real arithmetic but perturbing at least one local moment.
void warm() {
  const auto g=geometry();
  std::mt19937_64 gen(8301);
  auto draw=[&] {return double(gen()>>11)*0x1p-53;};
  P::Work input;
  const P::Vec low{.25,2.,1.5},high{.5,2.25,1.75};
  for(unsigned i=1;i<=65;++i) {
    const P::Vec x{low[0]+.25*draw(),low[1]+.25*draw(),low[2]+.25*draw()};
    const P::Vec v{-.11+.02*draw(),.02*draw()-.01,.02*draw()-.01};
    input.push_back({i,x,v,1.,1,i==65});
  }
  const P::CellView cell{{0,1,8,6},low,high,1.,1.,input.data(),input.size()};
  W::Planner on(policy(),g,request(),8301,true);
  auto result=on(cell,1);
  check(result.error.empty() && result.before==64 && !result.edits.empty() &&
        result.edits.size()<=4 && on.changed.size()==1,"missing valid warm edit");
  const auto& c=on.changed.front();
  check(c.expected.back()==1 && c.removed==result.edits.size(),"edited arrival");
  W::Planner same(policy(),g,request(),8301,true);
  same(cell,1);
  check(same.changed.front().expected==c.expected && same.draws()==on.draws(),"nonrepeatable draw");
  auto accumulate=[&](double error) {
    W::Moments m;
    P::Charge::Leaf leaf;
    leaf.low=low;
    leaf.width=.25;
    std::array<W::Real,8> direct{};
    std::size_t perturbed=0;
    for(std::size_t j=0;j<input.size();++j) {
      double now=c.expected[j];
      if(error && now && perturbed<2) now+=(perturbed++==0?error:-error);
      m.Add(input[j],now,leaf);
      for(unsigned corner=0;corner<8;++corner) {
        W::Real q=W::Real(now)-input[j].w;
        for(int d=0;d<3;++d) {
          const W::Real x=input[j].x[d];
          q*=4*((corner&(1u<<d)) ? x-low[d] : high[d]-x);
        }
        direct[corner]+=q;
      }
    }
    for(int i=0;i<8;++i) {
      const auto& a=m.delta[i];
      check(a.lo<=direct[i] && direct[i]<=a.hi,"independent corner outside interval");
    }
    return m;
  };
  W::Audit work;
  work.Advance(accumulate(0),c.index,1);
  check(work.maxima[W::CornerRel]<W::momentTolerance && work.maxima[W::DiagonalRel]<W::momentTolerance,
        "warm charge or pressure error");
  check(!work.maxima[W::Excess],"unexpected binary64 storage excess");
  work.Advance(accumulate(1.e-5),c.index,2);
  check(work.maxima[W::CornerRel]>W::momentTolerance && work.maxima[W::Excess]>0,
        "charge-canceling fault escaped");
  result.edits[0].inputs[15]=65;
  rejects([&]{W::EditedCell edited(cell,result);});
  rejects([&]{W::Moments m; m.Add(input.back(),.5,{});});
}

void clocks() {
  W::Audit test;
  P::CellKey site{0,1,0,0};
  auto update=[&](W::Count push,int change) {
    W::Moments m;
    m.delta[3]=P::Charge::Bound(change);
    m.gross[3]=8;
    test.BeginStep();
    test.Advance(m,site,push);
  };
  update(399,1);update(400,1);
  check(test.maxima[W::Peak]==2 && !test.maxima[W::LatePeak],"late prefix started early");
  update(401,-1);update(402,-1);
  check(test.maxima[W::Peak]==2 && test.maxima[W::LatePeak]==2 &&
        test.maxima[W::Excess]>1.9L && test.maxima[W::LateExcess]>1.9L,
        "late cancellation hid a prefix excursion");
  test.BeginStep();
  check(test.maxima[W::Peak]==2 && !test.maxima[W::CornerAbs],"no-edit push reset prefix");
}
}

int main() {
  try {
    check(W::SupportedPolicy(policy()),"wrong reference policy");
    auto bad=policy();
    bad.mergeMethod=P::MergeMethod::Fast;
    check(!W::SupportedPolicy(bad),"unsafe method admitted");
    bad=policy();
    bad.species=P::Species::Electrons;
    check(!W::SupportedPolicy(bad),"electron edit admitted");
    bad=policy();
    bad.scope=P::Scope::All;
    check(!W::SupportedPolicy(bad),"unrestricted scope admitted");
    masks(false);masks(true);warm();clocks();
    std::cout<<"PASS Phase 5 wind planner controls checks="<<checks<<'\n';
    return 0;
  } catch(const std::exception& e) {
    std::cerr<<"FAIL "<<e.what()<<'\n';
    return 1;
  }
}
