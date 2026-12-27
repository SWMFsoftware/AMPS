// PC1/PC2. No MPI and no mock mesh. These checks use the same parser,
// settings representation, dispatch and arithmetic as the owner fixture.
#include "ecsim/amr_policy_input.h"
#include "particle_population/population_weights.h"
#include "particle_population/population_selection.h"
#include "particle_population/population_presplit.h"
#include <iostream>
#include <stdexcept>
namespace A=PIC::FieldSolver::Electromagnetic::ECSIM::AMRPolicies;
namespace P=PIC::ParticlePopulation;
using namespace P;
namespace {
int tests=0;
void require(bool condition,const std::string& message) {
  if(!condition) throw std::runtime_error(message);
  ++tests;
}
A::Settings parse(const std::string& body,bool expected=true) {
  AMPS::Input::Document doc;
  auto status=AMPS::Input::ParseText("#begin amr: ecsim\n"+body+"\n#end amr\n","case.in",".",&doc);
  A::Settings s;
  if(status.ok()) status=A::ParseBlock(doc.root.blocks.at(0),s);
  require(status.ok()==expected,body+"\n"+status.message);
  if(expected) {
    auto wire=A::EncodePopulation(s);
    A::Settings copy;
    require(A::DecodePopulation(wire,copy) && A::PopulationDigest(s)==A::PopulationDigest(copy),
            "round-trip changed settings");
  } else require(s.population==A::Population::None && !s.baseParticlesPerCell,"failed parse changed settings");
  return s;
}
void parser() {
  parse("weight_transport = build-default");
  parse("particle_population = interface-presplit\nbase_particles_per_cell = 1");
  parse("particle_population = none\nbase_particles_per_cell = 1",false);
  parse("particle_population = interface-presplit",false);
  const std::string required="weight_transport=conservative\nparticle_population=adaptive\npopulation_scope=all\n"
                             "population_species=both\nbase_particles_per_cell=27\n";
  const auto merge=required+"population_action=merge-only\n";
  const auto port=merge+"population_backend=phase-space\n";
  const auto fast=port+"merge_method=fast\nmerge_old=16\nmerge_new=10\nmerge_tries=3\nmerge_ratio_max=4\n";
  const auto charge=port+"merge_method=charge\nmerge_old=16\nmerge_new=15\nmerge_tries=3\nmerge_ratio_max=4\n";
  const auto split=required+"population_action=split-only\npopulation_backend=phase-space\n";
  auto one=parse(merge);
  require(one.adaptive.backend==Backend::Amps && one.adaptive.locality==Locality::Local,"AMPS defaults");
  parse(merge+"amps_merge_locality=legacy\nlevel_ratio=1.3");
  parse(required+"population_action=both\ntarget_policy=constant-volume\nmin_per_axis=3");
  parse(port+"merge_method=accurate");
  parse(split+"split_method=velocity\nmax_weight_ratio=3\nsplit_density_floor_cm3=1.2e-9\n"
              "target_policy=interface\ncollar_cells=1");
  parse(fast+"merge_light=on\nlight_ratio_max=1.5");
  auto parsed=parse(fast);
  auto balanced=parse(charge);
  const auto diagonal=port+"merge_method=charge-diagonal\nmerge_old=16\nmerge_new=15\nmerge_tries=3\nmerge_ratio_max=4\n";
  auto directional=parse(diagonal);
  require(directional.adaptive.mergeMethod==MergeMethod::ChargeDiagonal &&
          A::EncodePopulation(directional)[13]==4 &&
          A::PopulationDigest(directional)!=A::PopulationDigest(balanced),"charge-diagonal wire identity");
  require(balanced.adaptive.mergeMethod==MergeMethod::Charge &&
          A::EncodePopulation(balanced)[13]==3 &&
          A::PopulationDigest(balanced)!=A::PopulationDigest(parsed),"charge wire identity");
  const auto wire=A::EncodePopulation(parsed);
  for(std::size_t i=0;i<wire.size();++i) {
    auto invalid=wire;
    invalid[i]=~std::uint64_t{0};
    A::Settings copy;
    require(!A::DecodePopulation(invalid,copy),"corrupt wire field "+std::to_string(i));
  }
  auto remove=[](std::string a,const std::string& k) {
    const auto i=a.find(k+"=");
    a.erase(i,a.find('\n',i)-i+1);
    return a;
  };
  // The geometric kernel has one elimination, twelve rows and four free
  // directions. Never treat the old fast deck as a valid charge policy or
  // accept a split that would change a surviving marker's trajectory.
  for(auto a:{"merge_old=15","merge_new=10","merge_tries=0","merge_ratio_max=0.99",
              "population_action=both","population_backend=amps","merge_method=unknown"})
    parse(remove(charge,std::string(a).substr(0,std::string(a).find('=')))+a,false);
  for(auto k:{"merge_old","merge_new","merge_tries","merge_ratio_max"}) parse(remove(charge,k),false);
  parse(charge+"merge_light=off",false);
  parse(charge+"merge_light=on\nlight_ratio_max=1.5",false);
  parse(charge+"light_ratio_max=4",false);
  for(auto k:{"population_scope","population_species","population_action","base_particles_per_cell",
              "weight_transport","population_backend","particle_population","merge_method","merge_old",
              "merge_new","merge_tries","merge_ratio_max"}) parse(remove(fast,k),false);
  for(auto a:{"split_limit=0.8","split_density_floor_cm3=0","merge_new=6","light_ratio_max=10",
              "amps_merge_locality=local","max_weight_ratio=1","split_method=spatial",
              "min_per_axis=1","level_ratio=inf","level_ratio=1e300","level_ratio=0","level_ratio=1xx",
              "collar_cells=2","bogus=on","merge_light=1","merge_limit=nan","merge_limit=.999"})
    parse(fast+a,false);
  for(auto a:{"merge_limit=1.5","merge_method=accurate","max_weight_ratio=0.99",
              "split_limit=0","split_limit=1.01","split_method=rotated","split_density_floor_cm3=-1"})
    parse(split+a,false);
  for(auto a:{"population_backend=bad","level_ratio=1\nlevel_ratio=1","merge_light=off",
              "amps_merge_locality=far","merge_old=6","target_policy=constant-volume\nmin_per_axis=4",
              "target_policy=interface\ncollar_cells=3"}) parse(merge+a,false);
  for(auto a:{"merge_new=4","merge_new=17","merge_old=10","merge_tries=0","merge_ratio_max=.5",
              "merge_old=2147483648","base_particles_per_cell=28","weight_transport=legacy"})
    parse(remove(fast,std::string(a).substr(0,std::string(a).find('=')))+a,false);
  std::cout<<A::PopulationReceipt(parsed)<<"\n";
}
void thresholds() {
  Policy p;
  p.action=Action::Both;
  p.baseParticlesPerCell=8;
  auto check=[&](int level,bool collar,double t,int lo,int hi,int g) {
    auto got=BuildTarget(p,level,collar);
    require(got.nominal==t && got.splitMax==lo && got.mergeMax==hi && got.splitGoal==g,"threshold");
  };
  check(0,false,8,6,12,8); check(1,false,9.6,7,14,8);
  p.levelRatio=2;
  check(1,false,16,12,24,12);
  p.baseParticlesPerCell=27;
  p.levelRatio=1.2345679012345678;
  require(BuildTarget(p,1,false).mergeMax==50,"reassociated threshold");
  p.levelRatio=1.2;
  p.targetPolicy=TargetPolicy::ConstantVolume;
  p.baseParticlesPerCell=64;
  check(1,false,8,6,12,8);
  p.targetPolicy=TargetPolicy::Interface;
  p.baseParticlesPerCell=8;
  check(0,true,64,51,96,64);
  check(1,true,8,6,12,8);
  p.baseParticlesPerCell=std::numeric_limits<int>::max()/8+1;
  require(!ValidatePolicy(p).empty(),"overflowed collar");
}
void oracle() {
  // Analytic six-to-five witness. Velocities, weights and solution are
  // dyadic, so checking the stored result requires no decimal tolerance.
  Work six(6);
  for(auto& r:six) r.w=1;
  six[1].v[0]=1; six[2].v[0]=-1; six[3].v[1]=1; six[4].v[2]=1;
  six[5].w=.5; six[5].v.fill(1./16);
  const std::vector<double> exact{765./512,1011./1024,979./1024,33./32,33./32};
  require(SolveWeights(six,5).weights==exact,"six-to-five solution");
  for(auto& r:six) for(double& x:r.v) x+=1048576;
  require(SolveWeights(six,5).weights==exact,"same constraints in a boosted frame");
  require(!SolveWeights(six,5,1.25),"ratio rejection");
  Work group(16);
  for(auto& r:group) { r.w=1; r.x.fill(.5); }
  for(int i=0;i<16;++i) {
    if(i<6) group[i].v[i/2]=i%2?-1:1;
    if(i>=10) { group[i].v[0]=i%2?-1:1; group[i].x[1]=i%2?.1:.9; }
  }
  auto w=SolveWeights(group,10,4);
  require(w.rank==5 && w.objective==6 && w.weights.size()==10,"weighted least change");
  Work after(group.begin(),group.begin()+10);
  for(int i=0;i<10;++i) {
    require(w.weights[i]==(i<6?2.:1.),"optimum weight");
    after[i].w=w.weights[i];
  }
  auto response=[](const Work& records) {
    // The sign-alternating nodal test function is 1-2y in this cell.
    // Its RHS response samples the shape product, not total number.
    std::array<double,4> q{};
    for(const auto& r:records) {
      for(int i=0;i<3;++i) q[i]+=r.w*r.v[i]*r.v[i];
      q[3]+=r.w*(1-2*r.x[1])*(1-2*r.x[1]);
    }
    return q;
  };
  auto a=response(group),b=response(after);
  require(a[0]==8 && a[1]==2 && a[2]==2 && std::abs(a[3]-3.84)<1e-14 &&
          b==std::array<double,4>{4,4,4,0},"response and pressure sensitivity");
  after[6].w+=.25; after[7].w-=.25;
  double obj=0;
  for(auto& r:after) obj+=(r.w-1)*(r.w-1);
  require(CheckTuple(group,after).empty() && obj==49./8 && obj>w.objective,"feasible nonminimum fault");
  for(auto& r:group) r.v.fill(0);
  require(!SolveWeights(group,10),"rank-deficient group");
}
void selection() {
  // Coarse Cartesian cells at prescribed distances from the central
  // patch. The owner provides cell keys and already-resolved species IDs.
  // These intentionally do not follow the order in the lunar deck.
  Policy p;
  p.baseParticlesPerCell=8;
  SelectionContext context;
  context.ion=7; context.electron=3;
  OwnerRequest request;
  request.step={17,1,2,4};
  context.centralPatch=true; context.windX=-1;
  context.halfWidth=4; context.coarseWidth=1;
  context.imposedB={0,1,0};
  context.previousField=[](CellKey cell) { return cell.i?Vec{1,0,0}:Vec{0,-1,0}; };
  CellView cell;
  cell.low={-8,0,0}; cell.high={-7,1,1};
  BodyFreePlanner ions(p,context,request,8054);
  ions(cell,3);
  ions(cell,7);
  cell.cell.level=1;
  ions(cell,7);
  require(ions.counts().selected==1 && ions.counts().masked==2,"coarse ion mask");
  p.species=Species::Both;
  cell.cell.level=0;
  BodyFreePlanner both(p,context,request,8054);
  both(cell,3);
  ++cell.cell.i;
  both(cell,3);
  require(both.counts().selected==1 && both.counts().fieldVeto==1,"independent B veto");
  request.mode=OwnerMode::IsolatedCommit;
  try {
    BodyFreePlanner invalid(p,context,request,8054);
    require(false,"restricted electron commit");
  } catch(const std::invalid_argument&) { ++tests; }
  p.species=Species::Ions;
  p.scope=Scope::DownstreamLateralCoarse;
  cell.low={2,6,0}; cell.high={3,7,1};
  BodyFreePlanner lateral(p,context,request,8054);
  lateral(cell,7);
  cell.high[0]=5;
  lateral(cell,7);
  require(lateral.counts().selected==1 && lateral.counts().masked==1,"lateral vs upstream");
  context.windX=1;
  try {
    BodyFreePlanner invalid(p,context,request,8054);
    require(false,"reversed wind accepted");
  } catch(const std::invalid_argument&) { ++tests; }
  p.scope=Scope::All;
  p.targetPolicy=TargetPolicy::Interface;
  p.action=Action::SplitOnly;
  p.backend=Backend::PhaseSpace;
  context.inCollar=[](CellKey key){ return key.i==1; };
  BodyFreePlanner collar(p,context,request,8054);
  Work markers;
  for(unsigned i=0;i<8;++i) markers.push_back({i+1,{.2+i*.05,.3,.4},{1,0,0},1,7,false});
  cell.low={}; cell.high={1,1,1}; cell.records=markers.data(); cell.size=markers.size();
  cell.cell.i=0;
  require(collar(cell,7).afterSplit==8,"ordinary target has no split");
  cell.cell.i=1;
  require(collar(cell,7).afterSplit==16,"raised interface target splits only once");
}
// Physically identical lists can arrive in different orders after exchange.
// Replay every edit, including sequential reuse, against its input keys.
// Test the deterministic AMPS stream independent of the recorded tape.
void order() {
  Work w;
  for(int i=0;i<64;++i) w.push_back({std::uint64_t(i+1),{.25+(i%31)/64.,.375,.25},
      {(.5-i%7)/12.,(i%5-.5)/9.,(i%3+.5)/6.},1,1,false});
  CellView c;
  c.high.fill(1); c.records=w.data(); c.size=w.size();
  Policy p; p.baseParticlesPerCell=27; p.locality=Locality::Legacy;
  const Step step{7,1,2,3};
  for(auto method:{MergeMethod::Unset,MergeMethod::Fast,MergeMethod::Charge,MergeMethod::ChargeDiagonal}) {
    const auto backend=method==MergeMethod::Unset ? Backend::Amps : Backend::PhaseSpace;
    p.backend=backend;
    if(backend==Backend::PhaseSpace) {
      p.locality=Locality::Local; p.mergeMethod=method;
      p.mergeOld=16; p.mergeNew=10; p.mergeTries=3; p.mergeRatioMax=4;
    }
    if(ChargeConstrained(method)) {
      p.mergeNew=15;
      for(auto& member:w) { member.x[1]=.375; member.x[2]=.25; }
      // The earlier fixed-y,z fixture has deficient corner rank. Verify
      // rejection before exercising order independence with a 3-D cloud.
      KeyedDraws cold(8054,c.cell,1,step);
      const auto skipped=Plan(p,BuildTarget(p,0,false),c,1,step,cold);
      require(skipped.error.empty() && skipped.edits.empty() && skipped.afterMerge==64 &&
              skipped.refusals.at("rank deficient charge constraints")==12,"coplanar charge merge");
      KeyedDraws sites(8055,c.cell,1,step);
      for(auto& member:w) for(int d=0;d<3;++d)
        member.x[d]=sites.Uniform(Stage::Merge,member.key,1,d);
    }
    KeyedDraws first(8054,c.cell,1,step),second(8054,c.cell,1,step);
    auto t=BuildTarget(p,0,false);
    auto a=Plan(p,t,c,1,step,first);
    std::reverse(w.begin(),w.end());
    auto b=Plan(p,t,c,1,step,second);
    require(a.error.empty() && b.error.empty() && !a.edits.empty() && a.edits.size()==b.edits.size() &&
            first.count()==second.count() && a.refusals==b.refusals,"order-dependent selection");
    for(std::size_t i=0;i<a.edits.size();++i) {
      const auto& x=a.edits[i];
      const auto& y=b.edits[i];
      require(x.inputs==y.inputs && x.stage==y.stage && x.outputs.size()==y.outputs.size(),"ordered edit");
      for(std::size_t j=0;j<x.outputs.size();++j) {
        auto& l=x.outputs[j]; auto& r=y.outputs[j];
        require(l.key==r.key && l.x==r.x && l.v==r.v && l.w==r.w,"order-dependent survivor");
      }
    }
  }
}
void planner() {
  const Step step{32,1,1,1};
  CellView view;
  view.cell={1,3,5,8};
  view.high.fill(1);
  KeyedDraws draws(8054,view.cell,7,step);
  // Generated independently by integer arithmetic with modulo 2^64.
  const double known[]{0x1.24f8e2f3380ecp-3,0x1.d61e4038b0313p-1,0x1.4edcbee2cfcbfp-1};
  for(int i:{2,1,0}) require(draws.Uniform(Stage::Merge,9,0,i)==known[i],"population draw");
  const std::vector<Draw> tape{{Stage::Heavy,2,1,0,.125}};
  TapeDraws replay(tape);
  require(replay.Uniform(Stage::Heavy,2,1,0)==.125,"tape read");
  replay.Finish();
  for(int fault=0;fault<3;++fault) {
    TapeDraws probe(tape);
    try {
      if(fault==0) probe.Finish();
      if(fault==1) probe.Uniform(Stage::Split,2,1,0);
      if(fault==2) { probe.Uniform(Stage::Heavy,2,1,0); probe.Uniform(Stage::Heavy,2,1,0); }
      require(false,"tape fault survived");
    } catch(const std::invalid_argument&) { ++tests; }
  }
  Policy p;
  p.baseParticlesPerCell=8; p.backend=Backend::PhaseSpace; p.action=Action::SplitOnly;
  Work w{{1,{.2,.2,.2},{1,0,0},1,7,false},{2,{.4,.2,.2},{1,0,0},1,7,true},
         {3,{.3,.2,.2},{1,0,0},1,4,false}};
  view.records=w.data(); view.size=w.size(); view.numberUnit=2e6; view.volumeM3=2;
  auto run=[&] { return Plan(p,BuildTarget(p,1,false),view,7,step,draws); };
  p.splitDensityFloorCm3=std::nextafter(1.,2.);
  auto skipped=run();
  require(skipped.before==1 && skipped.edits.empty() && skipped.refusals.count("density floor"),"density cutoff");
  p.splitDensityFloorCm3=1;
  auto result=run();
  require(result.error.empty() && result.before==1 && result.edits.size()==1 &&
          result.afterSplit==2 && result.edits[0].inputs[0]==1 && result.edits[0].outputs[0].key>3,
          "fresh arrivals or foreign species consumed");
  view.high[1]=2;
  require(!run().error.empty(),"noncubic phase space");
  view.high[1]=1; w[0].v[1]=std::numeric_limits<double>::infinity();
  require(!run().error.empty(),"infinite velocity");
  w[0].v[1]=0; w[0].key=2;
  require(!run().error.empty(),"duplicate identity");
  Vec minus,plus;
  require(SamePieceSplit(view.low,view.high,{.25,.5,.5},{1,0,0},1,minus,plus) &&
          minus[0]==.1875 && plus[0]==.3125,"legacy h/16 cap");
  require(!SamePieceSplit(view.low,view.high,{.5,.5,.5},{1,0,0},1,minus,plus),"all axes at shape knots");
}
}
int main() {
  try {
    parser(); thresholds(); oracle(); planner(); selection(); order();
    std::cout<<"PASS population policy and numerical checks="<<tests<<"\n";
    return 0;
  } catch(const std::exception& e) {
    std::cerr<<"FAIL after "<<tests<<" checks: "<<e.what()<<"\n";
    return 1;
  }
}
