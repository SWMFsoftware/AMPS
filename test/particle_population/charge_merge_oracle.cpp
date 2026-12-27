// Send exact binary64 fixtures through the production population routines.
// This adapter performs no merge or independent solution of its own. The
// Python reader reconstructs all moments and field traces without calling
// AMPS. The emitted max_digits10 tokens preserve the doubles read by AMPS.
#include "particle_population/population_charge_merge.h"
#include "particle_population/population_policy.h"
#include "ecsim/composite_nodal.h"

#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace P=PIC::ParticlePopulation;
namespace N=PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal;

namespace {
// Select a leaf in [0,6]^3. Ticks are also physical distance units here.
// The 26 coarse leaves and 8 children form a closed rectangular box. A
// child touches coarse traces on three faces, their edges and one corner.
std::vector<N::Leaf> mesh() {
  std::vector<N::Leaf> leaves;
  for(int i=0;i<6;i+=2) for(int j=0;j<6;j+=2) for(int k=0;k<6;k+=2)
    if(i!=2 || j!=2 || k!=2) leaves.push_back({{i,j,k},2});
  for(int i=2;i<4;++i) for(int j=2;j<4;++j) for(int k=2;k<4;++k)
    leaves.push_back({{i,j,k},1});
  return leaves;
}

// Scatter the signed load into one component. Each species is tested
// separately, so cancellation in a quasi-neutral plasma cannot hide a
// mistake. Output physical coordinates of the independent masters, never
// the operator's private numbering. Testing before *and* after prevents
// the same bad trace on both sides from looking like charge conservation.
void scatter(const N::Operator& op,std::size_t leaf,const N::Leaf& geometry,
             const P::Work& records) {
  N::Values loads(3*op.nodes.size(),0.);
  for(const auto& r:records) {
    auto shape=op.Shape(leaf,geometry,r.x);
    N::Operator::Scatter(shape,{1.,0.,0.},r.species==0 ? -r.w:r.w,loads);
  }
  std::cout<<'[';
  const char* separator="";
  for(std::size_t i=0;i<op.nodes.size();++i) if(loads[3*i]!=0) {
    const auto& x=op.nodes[i];
    std::cout<<separator<<'['<<x[0]<<','<<x[1]<<','<<x[2]<<','<<loads[3*i]<<']';
    separator=",";
  }
  std::cout<<']';
}

void record(const P::Record& r) {
  std::cout<<'['<<r.key<<','<<r.species<<','<<r.arrival;
  for(double x:r.x) std::cout<<','<<x;
  for(double v:r.v) std::cout<<','<<v;
  std::cout<<','<<r.w<<']';
}

void execute(const std::vector<N::Leaf>& leaves,const N::Operator& op,const std::string& name) {
  int mode,species;
  double draw,ratio,base;
  std::size_t leaf,size;
  if(!(std::cin>>mode>>species>>draw>>ratio>>base>>leaf>>size) || size>1024)
    throw std::invalid_argument("malformed oracle header");
  // Independent bits choose the direct kernel or planner and select the
  // scalar or diagonal pressure rows. Keep each method independently
  // replayable from its own archived input, without external settings.
  const bool planned=(mode&1)!=0,diagonal=(mode&2)!=0;
  const auto& geometry=leaves.at(leaf);
  P::Work old(size);
  for(auto& r:old) {
    r.species=species;
    std::cin>>r.key>>r.arrival;
    for(double& x:r.x) std::cin>>x;
    for(double& v:r.v) std::cin>>v;
    if(!(std::cin>>r.w)) throw std::invalid_argument("malformed oracle record");
  }
  P::CellView cell;
  cell.records=old.data();
  cell.size=old.size();
  cell.base=base;
  cell.cell.level=geometry.width==1 ? 1:0;
  for(int d=0;d<3;++d) {
    cell.low[d]=geometry.lower[d];
    cell.high[d]=geometry.lower[d]+geometry.width;
  }
  std::cout<<"{\"name\":"<<std::quoted(name);
  P::Work after;
  std::string error;
  if(!planned) {
    const auto r=diagonal ? P::SolveChargeDiagonalWeights(old,cell,ratio,draw)
                          : P::SolveChargeWeights(old,cell,ratio,draw);
    error=r.error;
    std::cout<<",\"rank\":"<<r.rank<<",\"weights\":[";
    for(std::size_t i=0;i<r.weights.size();++i) {
      if(i) std::cout<<',';
      const double w=r.weights[i];
      std::cout<<w;
      if(w!=0) {
        after.push_back(old.at(i));
        after.back().w=w;
      }
    }
    std::cout<<']';
  } else {
    // The ordinary shared dispatch owns the draw stream, threshold,
    // arrival mask and slot permutation. The test uses an immutable
    // view, never Owner::Commit. Assemble a detached post-edit copy to
    // send to the field operator. Independently replay each edit in
    // Python and verify slot identities as well as the physical rows.
    P::Policy p;
    p.backend=P::Backend::PhaseSpace;
    p.baseParticlesPerCell=27;
    p.mergeMethod=diagonal ? P::MergeMethod::ChargeDiagonal:P::MergeMethod::Charge;
    p.mergeOld=16; p.mergeNew=15; p.mergeTries=3; p.mergeRatioMax=4;
    const P::Step step{1,0,0,0};
    P::KeyedDraws draws(8054,cell.cell,species,step);
    const auto t=P::BuildTarget(p,cell.cell.level,false);
    const auto r=P::Plan(p,t,cell,species,step,draws);
    error=r.error;
    std::cout<<",\"counts\":["<<r.before<<','<<r.afterMerge<<"],\"edits\":[";
    std::map<P::RecordKey,P::Record> detached;
    for(const auto& member:old) detached.emplace(member.key,member);
    for(std::size_t n=0;n<r.edits.size();++n) {
      const auto& change=r.edits[n];
      if(n) std::cout<<',';
      std::cout<<"[[";
      for(std::size_t i=0;i<change.inputs.size();++i) {
        if(i) std::cout<<',';
        std::cout<<change.inputs[i];
        detached.erase(change.inputs[i]);
      }
      std::cout<<"],[";
      for(std::size_t i=0;i<change.outputs.size();++i) {
        if(i) std::cout<<',';
        const auto& member=change.outputs[i];
        record(member);
        detached.emplace(member.key,member);
      }
      std::cout<<"]]";
    }
    std::cout<<']';
    for(const auto& p:detached) after.push_back(p.second);
  }
  std::cout<<",\"error\":"<<std::quoted(error);
  if(error.empty()) {
    std::cout<<",\"before\":";
    scatter(op,leaf,geometry,old);
    std::cout<<",\"after\":";
    scatter(op,leaf,geometry,after);
  }
  // Interactive flushing allows the reference to locate the probability
  // transition on one tuple without reopening the program for each bit.
  std::cout<<"}\n"<<std::flush;
}
}

int main() {
  try {
    std::cout<<std::setprecision(std::numeric_limits<double>::max_digits10);
    const auto leaves=mesh();
    const N::Operator op(leaves,1.,2);
    std::string name;
    while(std::cin>>name) execute(leaves,op,name);
  } catch(const std::exception& e) {
    std::cerr<<"charge merge adapter: "<<e.what()<<'\n';
    return 2;
  }
}
