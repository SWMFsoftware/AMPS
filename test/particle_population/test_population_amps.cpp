// PC1 standalone verification. Exercise the production AMPS search and
// tuple reconstruction with fixed binary64 records and an explicit draw tape.
// Independently score all five laboratory moments, weighted spatial
// moments, and centered kinetic energy in extended precision.
#include "population_amps.h"
#include "population_draws.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>

namespace {

using namespace PIC::ParticlePopulation;
using Real=long double;
static_assert(std::numeric_limits<Real>::digits>std::numeric_limits<double>::digits,
    "AMPS oracle needs a wider significand than the stored doubles");

void Require(bool condition,const char* error) {
  if (!condition) throw std::runtime_error(error);
}

Record Marker(RecordKey key,Vec x,Vec v,double w=1) {
  return {key,x,v,w,0,false};
}

class Tape : public DrawSource {
 public:
  double Uniform(Stage stage,std::uint64_t group,std::uint64_t attempt,
      std::uint64_t ordinal) override {
    Require(stage==Stage::Merge,"non-merge stage requested a draw");
    Require(ordinal==calls.size()%2,"wrong draw order within a tuple");
    calls.emplace_back(group,attempt,ordinal);
    return ordinal==0 ? 0.375 : 0.125;
  }
  std::vector<std::tuple<std::uint64_t,std::uint64_t,std::uint64_t>> calls;
};

struct Result {
  CellPlan plan;
  Tape tape;
};

Result Run(const Work& original,Policy policy,Target target,double base=1) {
  CellView cell;
  cell.low={0,0,0};
  cell.high={1,1,1};
  cell.base=base;
  cell.size=original.size();
  cell.records=original.data();
  Work work=original;
  RecordKey next=1000;
  Result result;
  result.plan.before=work.size();
  PlanAmps({policy,target,cell,true},work,next,result.tape,result.plan);
  Require(result.plan.error.empty(),"unexpected kernel error");
  return result;
}

std::size_t Refusals(const CellPlan& plan,const std::string& reason) {
  const auto found=plan.refusals.find(reason);
  return found==plan.refusals.end() ? 0 : found->second;
}

Policy MergePolicy(Locality locality=Locality::Local) {
  Policy policy;
  policy.locality=locality;
  return policy;
}

Policy SplitPolicy() {
  Policy policy;
  policy.action=Action::SplitOnly;
  return policy;
}

std::array<Real,8> Moments(const Record& p) {
  const Real x=p.v[0],y=p.v[1],z=p.v[2],w=p.w;
  return {w,w*x,w*y,w*z,w*(x*x+y*y+z*z),
          w*Real(p.x[0]),w*Real(p.x[1]),w*Real(p.x[2])};
}

Real oracleResidual=0,thermalStorageFraction=0;

void CheckConservation(const Work& original,const CellPlan& plan,bool cold=false) {
  std::map<RecordKey,Record> current;
  for (const auto& p:original) current.emplace(p.key,p);
  std::set<RecordKey> used;
  for (const auto& p:original) used.insert(p.key);
  for (const auto& edit:plan.edits) {
    Work before;
    for (const auto key:edit.inputs) {
      before.push_back(current.at(key));
      current.erase(key);
    }
    std::array<Real,8> difference{},gross{},reference{};
    for (const auto& p:before) {
      const auto values=Moments(p);
      for (std::size_t j=0;j<values.size();++j) {
        reference[j]+=values[j];
        difference[j]-=values[j];
        gross[j]+=std::abs(values[j]);
      }
    }
    for (const auto& p:edit.outputs) {
      Require(used.insert(p.key).second,"output did not receive a new key");
      Require(current.emplace(p.key,p).second,"duplicate output key");
      Require(p.species==before.front().species && p.w>0,"invalid output member");
      const auto values=Moments(p);
      for (std::size_t j=0;j<values.size();++j) {
        difference[j]+=values[j];
        gross[j]+=std::abs(values[j]);
      }
      for (std::size_t d=0;d<3;++d) {
        const Real mean=reference[5+d]/reference[0];
        Require(std::abs(Real(p.x[d])-mean)<=1e-11L,"wrong reconstructed position");
      }
    }
    for (std::size_t j=0;j<difference.size();++j) {
      Require(std::abs(difference[j])<=2e-13L*gross[j],"nonconservative tuple");
      if (gross[j]>0) {
        const Real residual=std::abs(difference[j])/gross[j];
        oracleResidual=std::max(oracleResidual,residual);
      }
    }

    // Use one pre-tuple reference frame on both sides. Only the cold
    // translated case uses the half-ulp storage allowance in each velocity.
    Real energyDifference=0,energyGross=0,storage=0;
    for (int side=0;side<2;++side) {
      for (const auto& p:(side==0 ? before : edit.outputs)) {
        for (std::size_t d=0;d<3;++d) {
          const Real u=Real(p.v[d])-reference[d+1]/reference[0];
          const Real energy=Real(p.w)*u*u;
          energyDifference+=side==0 ? -energy : energy;
          energyGross+=energy;
          const double next=std::nextafter(p.v[d],std::numeric_limits<double>::infinity());
          const Real e=(Real(next)-p.v[d])/2;
          storage+=Real(p.w)*(2*std::abs(u)*e+e*e);
        }
      }
    }
    if (cold) {
      Require(std::abs(energyDifference)<=storage,"cold thermal residual exceeds storage bound");
      const Real fraction=std::abs(energyDifference)/storage;
      thermalStorageFraction=std::max(thermalStorageFraction,fraction);
    }
    else {
      Require(std::abs(energyDifference)<=2e-13L*energyGross,"nonconservative centered energy");
    }
  }
  Require(current.size()==plan.afterMerge,"edit replay count disagrees with sweep count");
}

void ShortAndThresholdTests() {
  const Target split{3,2,4,3},merge{2,1,3,2};
  const Vec x{.25,.25,.25},v{1,2,3};
  Work work;
  Require(Run(work,SplitPolicy(),split).plan.edits.empty(),"empty split");
  work.push_back(Marker(1,x,v));
  const auto singleton=Run(work,SplitPolicy(),split);
  Require(singleton.plan.edits.empty() && Refusals(singleton.plan,"short-pair-list")==1,
      "singleton split attempted");
  work.push_back(Marker(2,x,v));
  const auto paired=Run(work,SplitPolicy(),split);
  Require(paired.plan.afterSplit==3 && paired.plan.edits.size()==1,"split threshold not inclusive");
  CheckConservation(work,paired.plan);
  work.push_back(Marker(3,x,v));
  Require(Run(work,SplitPolicy(),split).plan.edits.empty(),"split above threshold");
  Require(Run(work,MergePolicy(),merge).plan.edits.empty(),"merge threshold equality triggered");
  work.push_back(Marker(4,x,v));
  Require(Run(work,MergePolicy(),merge).plan.edits.size()==1,"no merge above threshold");
}

void PairTests() {
  const Target target{3,2,4,3};
  Work work{Marker(1,{.25,.25,.25},{1,0,0},3),
            Marker(2,{.75,.25,.25},{-1,0,0},2)};
  const auto equality=Run(work,SplitPolicy(),target);
  Require(equality.plan.edits.size()==1,"speed ratio equality rejected");
  Require(equality.plan.edits.front().inputs==std::vector<RecordKey>{1,2},
      "two-member bin did not retain discovery order");
  CheckConservation(work,equality.plan);
  const auto& out=equality.plan.edits.front().outputs;
  const Real mean=(Real(3)-2)/5;
  const Real expected=mean+std::sqrt(Real(3)/2)*(1-mean);
  Require(std::abs(Real(out[0].v[0])-expected)<=1e-11L,"wrong pair velocity");
  work[0].w=std::nextafter(3.0,2.0);
  const auto below=Run(work,SplitPolicy(),target);
  Require(below.plan.edits.empty() && Refusals(below.plan,"pair-speed-ratio")>0,
      "speed ratio below equality passed");

  work[0].w=2;
  Require(Run(work,SplitPolicy(),target).plan.edits.empty(),"opposite streams split");
  work[0].v[0]+=3;
  work[1].v[0]+=3;
  const auto boosted=Run(work,SplitPolicy(),target);
  Require(boosted.plan.edits.size()==1,"common boost did not change the stored-frame ratio");
  CheckConservation(work,boosted.plan);

  work[0].v=work[1].v={0,0,0};
  const auto zero=Run(work,SplitPolicy(),target);
  Require(zero.plan.edits.empty() && Refusals(zero.plan,"pair-undefined-speed-ratio")>0,
      "adaptive zero denominator was not refused");
  AmpsSweep legacy;
  legacy.goal=3;
  legacy.legacyZeroSpeed=true;
  std::size_t legacyCount=0;
  const auto accept=[&](const AmpsTuple&,AmpsTuple&) {++legacyCount;return true;};
  auto oldWork=work;
  Require(SweepAmps(oldWork,legacy,accept).empty() && legacyCount==1 && oldWork.size()==3,
      "legacy zero denominator behavior changed");

  work[0].v=work[1].v={1e-120,0,0};
  Require(Run(work,SplitPolicy(),target).plan.edits.size()==1,"finite low speed pair rejected");
  work[0].v=work[1].v={1e-300,0,0};
  const auto underflow=Run(work,SplitPolicy(),target);
  Require(underflow.plan.edits.empty() && Refusals(underflow.plan,"pair-undefined-speed-ratio")>0,
      "underflowed denominator passed");

  work[0].v=work[1].v={2,3,4};
  work[0].w=1e-4;
  work[1].w=1;
  Require(Run(work,SplitPolicy(),target).plan.edits.size()==1,"weight floor equality rejected");
  work[0].w=std::nextafter(1e-4,0.0);
  const auto light=Run(work,SplitPolicy(),target);
  Require(light.plan.edits.empty() && Refusals(light.plan,"pair-low-weight")>0,
      "pair below weight floor passed");

  work[0].w=work[1].w=1e-50;
  const auto tiny=Run(work,SplitPolicy(),target);
  Require(tiny.plan.edits.empty() && Refusals(tiny.plan,"unrepresentable weight")>0,
      "pair emitted an unrepresentable stored correction");
}

void TripletTests() {
  const Target target{2,1,2,2};
  Work work{Marker(1,{.25,.25,.25},{1,0,0}),
            Marker(2,{.50,.25,.25},{1,0,0}),
            Marker(3,{.75,.25,.25},{1,0,0})};
  const auto spatial=Run(work,MergePolicy(),target);
  Require(spatial.plan.edits.empty() && spatial.tape.calls.empty() &&
      Refusals(spatial.plan,"spatial-octant")==6,"octant restriction or count is wrong");
  const auto replay=Run(work,MergePolicy(Locality::Legacy),target);
  Require(replay.plan.edits.size()==1 && replay.tape.calls.size()==2,
      "legacy triplet rejected across octants");
  CheckConservation(work,replay.plan);

  AmpsSweep velocityFloor;
  velocityFloor.search=AmpsSearch::VelocityFloorTriplet;
  velocityFloor.goal=2;
  const auto accept=[](const AmpsTuple&,AmpsTuple&) {return true;};
  const auto draw=[](std::uint64_t,std::uint64_t) {return std::array<double,2>{.375,.125};};
  auto offline=work;
  Require(SweepAmps(offline,velocityFloor,accept,draw).empty() && offline.size()==2,
      "five-bin control enforced octants");

  work[0].x[0]=.5;
  const auto upper=Run(work,MergePolicy(),target);
  Require(upper.plan.edits.size()==1,"midplane did not belong to upper octant");
  CheckConservation(work,upper.plan);

  work.push_back(Marker(4,work.front().x,work.front().v));
  const auto disjoint=Run(work,MergePolicy(),target);
  Require(disjoint.plan.edits.size()==1 && disjoint.plan.afterMerge==3 &&
      Refusals(disjoint.plan,"prior-participation")==3 &&
      Refusals(disjoint.plan,"unresolved-excess")==1,"local original was reused");
  CheckConservation(work,disjoint.plan);
  const auto repeated=Run(work,MergePolicy(Locality::Legacy),target);
  Require(repeated.plan.edits.size()==2 && repeated.plan.afterMerge==2 &&
      repeated.tape.calls.size()==4,"legacy selector did not reuse its survivors");
  Require(repeated.tape.calls[2]==decltype(repeated.tape.calls)::value_type{0,1,0},
      "legacy bin attempt ordinals changed");
  CheckConservation(work,repeated.plan);

  const Vec x{.25,.3,.35};
  work={Marker(1,x,{0,0,0}),Marker(2,x,{100,0,0}),Marker(3,x,{41,0,0},2),
        Marker(4,x,{45,0,0},1),Marker(5,x,{52,0,0},3)};
  const Target four{4,3,4,4};
  const auto coarsened=Run(work,MergePolicy(),four);
  Require(coarsened.plan.edits.size()==1 && coarsened.tape.calls.size()==2,
      "five-bin triplet unavailable");
  Require(coarsened.tape.calls.front()==decltype(coarsened.tape.calls)::value_type{8016,0,0},
      "triplet selected outside its padded five-bin partition");
  Require(coarsened.plan.edits.front().inputs==std::vector<RecordKey>{4,3,5},
      "triplet did not select lowest weights first");
  CheckConservation(work,coarsened.plan);
  const Real mean=(Real(45)+2*Real(41)+3*Real(52))/6;
  const Real a=std::sqrt((std::pow(Real(45)-mean,2)+2*std::pow(Real(41)-mean,2)+3*std::pow(Real(52)-mean,2))/6);
  const Real expected=mean+a*std::sqrt(Real(15)/32);
  const auto& out=coarsened.plan.edits.front().outputs;
  Require(std::abs(Real(out[0].v[0])-expected)<=1e-9L,"wrong isotropic Cartesian velocity");

  work={Marker(1,x,{1e8,.25,-.5}),Marker(2,x,{1e8+.05,.251,-.5},2),
        Marker(3,x,{1e8+.12,.248,-.499},4)};
  const auto cold=Run(work,MergePolicy(Locality::Legacy),target);
  Require(cold.plan.edits.size()==1,"cold drifting triplet rejected");
  CheckConservation(work,cold.plan,true);
}

void FieldLineTest() {
  const Vec x{.25,.3,.35};
  Work work{Marker(1,x,{1,0,0}),Marker(2,x,{2,0,0}),Marker(3,x,{3,0,0})};
  const Work original=work;
  AmpsSweep sweep;
  sweep.search=AmpsSearch::LegacyTriplet;
  sweep.goal=2;
  sweep.fieldLine=true;
  int draws=0;
  CellPlan plan;
  const auto draw=[&](std::uint64_t,std::uint64_t) {
    draws+=2;
    return std::array<double,2>{.375,.125};
  };
  const auto accept=[&](const AmpsTuple& before,AmpsTuple& after) {
    Edit edit;
    for (std::size_t i=0;i<before.size;++i) edit.inputs.push_back(before.records[i].key);
    after.records[0].key=4;
    after.records[1].key=5;
    edit.outputs.assign(after.records.begin(),after.records.begin()+after.size);
    plan.edits.push_back(std::move(edit));
    return true;
  };
  Require(SweepAmps(work,sweep,accept,draw).empty(),"legacy field-line tuple failed");
  plan.afterMerge=work.size();
  Require(draws==2 && work.size()==2 && work[0].v[2]==0 && work[1].v[2]==0,
      "field-line tuple did not preserve its two-coordinate direction and draw count");
  CheckConservation(original,plan);
}

void CountGridTests() {
  constexpr int counts[]{0,1,2,3,5,6,7,8,12,13,15,16,27,40,41,64,96,97};
  const Vec x{.25,.3,.35},v{2,3,4};
  for (const int species:{0,1}) {
    for (const int n:counts) {
      Work work;
      for (int i=0;i<n;++i) {
        work.push_back(Marker(i+1,x,v));
        work.back().species=species;
      }
      const Target target{8,6,12,8};
      const auto split=Run(work,SplitPolicy(),target);
      const int expectedSplit=(n>=2 && n<=6) ? 8 : n;
      Require(split.plan.afterSplit==static_cast<std::size_t>(expectedSplit),"wrong split grid count");
      CheckConservation(work,split.plan);

      const auto local=Run(work,MergePolicy(),target);
      const int expectedLocal=n<=12 ? n : std::max(8,n-n/3);
      Require(local.plan.afterMerge==static_cast<std::size_t>(expectedLocal),"wrong local grid count");
      CheckConservation(work,local.plan);

      const auto replay=Run(work,MergePolicy(Locality::Legacy),target);
      const int expectedReplay=n<=12 ? n : 8;
      Require(replay.plan.afterMerge==static_cast<std::size_t>(expectedReplay),"wrong legacy grid count");
      CheckConservation(work,replay.plan);
    }
  }
}

void StoredStateTests() {
  // For these stored weights and block base, dividing by the block base and
  // reading the stored correction rounds the first triplet's output by one ulp.
  const double base=.024185723159746986;
  const Vec x{.25,.3,.35},v{2,3,4};
  Work work{Marker(1,x,v,.0860694945710333),Marker(2,x,v,.046638502614835355),
            Marker(3,x,v,.10104331262293526),Marker(4,x,v,.09440558753949466)};
  const Target target{2,1,2,2};
  const auto replay=Run(work,MergePolicy(Locality::Legacy),target,base);
  Require(replay.plan.edits.size()==2,"stored-weight replay did not reach second tuple");
  const double nominal=(work[1].w+work[0].w+work[3].w)*.5;
  const double represented=(nominal/base)*base;
  Require(nominal!=represented && replay.plan.edits[0].outputs[0].w==represented,
      "intermediate output did not use the stored correction round trip");
  CheckConservation(work,replay.plan);

  // All parents lie one ulp inside the upper face. The explicitly rounded
  // weighted mean rounds to the face and cannot be accepted in this cell.
  const Vec edge{std::nextafter(1.0,0.0),.3,.35};
  work={Marker(1,edge,v,.10514367047975848),Marker(2,edge,v,.4500028536191891),
        Marker(3,edge,v,.4696884831386048)};
  const auto boundary=Run(work,MergePolicy(),target);
  Require(boundary.plan.edits.empty() && Refusals(boundary.plan,"position-outside-cell")>0,
      "a reconstructed marker on the upper face entered the cell plan");
}

}

int main() {
  try {
    ShortAndThresholdTests();
    std::cout<<"PASS AMPS short lists and count thresholds\n";
    PairTests();
    std::cout<<"PASS AMPS split geometry, stored-frame ratio and weight guards\n";
    TripletTests();
    std::cout<<"PASS AMPS merge partitions, octants, reuse and draw tape\n";
    FieldLineTest();
    std::cout<<"PASS AMPS legacy field-line direction and draw count\n";
    CountGridTests();
    std::cout<<"PASS AMPS count grid for both species\n";
    StoredStateTests();
    std::cout<<"PASS AMPS stored correction and half-open cell guards\n";
    std::cout<<"max oracle normalized residual "<<oracleResidual
             <<"\nmax cold thermal storage fraction "<<thermalStorageFraction<<"\n";
  }
  catch (const std::exception& error) {
    std::cerr<<"FAIL AMPS "<<error.what()<<"\n";
    return 1;
  }
}
