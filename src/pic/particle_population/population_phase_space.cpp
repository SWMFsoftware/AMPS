#include "population_phase_space.h"
#include "population_draws.h"
#include "population_weights.h"
#include "population_charge_merge.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace PIC::ParticlePopulation {
namespace {

using Indices=std::vector<std::size_t>;
constexpr double relativeTie=1e-9;
constexpr double positionInset=1e-10;
constexpr double spatialSpeedSquaredFloor=1e-13;
constexpr double pairSpeedFloor=1e-16;
constexpr double mergeSpeedFloor=1e-13;
constexpr double mergeOverlap=0.125;
constexpr double proximityLimit=0.6;
constexpr long double momentTolerance=2e-13L;
constexpr int mortonBins=8;
constexpr int accurateOld=6;
constexpr int accurateNew=5;
constexpr long double twoPi=6.283185307179586476925286766559L;

void Refuse(CellPlan& plan,const std::string& reason) {
  ++plan.refusals[reason];
}

void Trace(PhaseSpaceTrace* trace,Stage stage,PhaseSpaceSelection selection,
           std::uint64_t group,std::uint64_t attempt,const Work& work,const Indices& members) {
  if (!trace) return;
  std::vector<RecordKey> keys;
  keys.reserve(members.size());
  for (auto i:members) keys.push_back(work[i].key);
  trace->Selection(stage,selection,group,attempt,keys);
}

Indices All(std::size_t size) {
  Indices indices(size);
  std::iota(indices.begin(),indices.end(),0);
  return indices;
}

// A relative-error comparison between arbitrary pairs is nontransitive.
// Form ties around the leading value of each sorted run to give the sort a
// strict ordering. Restore input occurrence order for ties in both keys.
template<class Primary,class Secondary>
void NearOrder(Indices& indices,Primary primary,Secondary secondary,bool ascending) {
  using Item=std::pair<std::size_t,std::size_t>;
  std::vector<Item> ranked;
  ranked.reserve(indices.size());
  for (std::size_t i=0;i<indices.size();++i) ranked.emplace_back(indices[i],i);
  const auto earlier=[ascending](double left,double right) {
    return ascending ? left<right : left>right;
  };
  const auto tied=[](double left,double right) {
    return left==right || std::fabs(left-right)<=relativeTie*(std::fabs(left)+std::fabs(right));
  };
  const auto byPrimary=[&](const Item& left,const Item& right) {
    return earlier(primary(left.first),primary(right.first));
  };
  const auto bySecondary=[&](const Item& left,const Item& right) {
    return earlier(secondary(left.first),secondary(right.first));
  };
  std::stable_sort(ranked.begin(),ranked.end(),byPrimary);
  for (auto begin=ranked.begin();begin!=ranked.end();) {
    const auto end=std::find_if_not(begin+1,ranked.end(),[&](const Item& item) {
      return tied(primary(begin->first),primary(item.first));
    });
    std::stable_sort(begin,end,bySecondary);
    for (auto tieBegin=begin;tieBegin!=end;) {
      const auto tieEnd=std::find_if_not(tieBegin+1,end,[&](const Item& item) {
        return tied(secondary(tieBegin->first),secondary(item.first));
      });
      std::sort(tieBegin,tieEnd,[](const Item& left,const Item& right) {
        return left.second<right.second;
      });
      tieBegin=tieEnd;
    }
    begin=end;
  }
  for (std::size_t i=0;i<indices.size();++i) indices[i]=ranked[i].first;
}

Indices LocationOrder(const Work& work) {
  auto order=All(work.size());
  NearOrder(order,[&](auto i){return work[i].x[0];},[&](auto i){return work[i].v[0];},false);
  return order;
}

double SquaredLength(const Vec& vector) {
  return vector[0]*vector[0]+vector[1]*vector[1]+vector[2]*vector[2];
}

Vec ReferenceVelocity(const Record& particle,double scale) {
  return {particle.v[0]*scale,particle.v[1]*scale,particle.v[2]*scale};
}

int Bin(double coordinate,double low,double inverseWidth,int count) {
  const double scaled=std::floor((coordinate-low)*inverseWidth);
  return static_cast<int>(std::clamp(scaled,0.0,static_cast<double>(count-1)));
}

unsigned Morton(const std::array<int,3>& bin) {
  unsigned key=0;
  // Interleave the three bits of each index, with x in the low bit.
  for (unsigned bit=0;bit<3;++bit)
    for (unsigned axis=0;axis<3;++axis)
      key|=((static_cast<unsigned>(bin[axis])>>bit)&1u)<<(3*bit+axis);
  return key;
}

bool AcceptSplit(Stage stage,const Indices& parents,const Work& before,Work&& after,
                 const CellView& cell,Work& work,RecordKey& nextKey,CellPlan& plan) {
  if (const auto error=CheckTuple(before,after,cell.base); !error.empty()) {
    Refuse(plan,error);
    return false;
  }
  // Reuse parent slots in the prescribed order and append daughters only
  // after the original members. Replace input keys even in a reused slot.
  if (after.size()>std::numeric_limits<RecordKey>::max()-nextKey) {
    plan.error="phase-space output key overflow";
    return false;
  }
  Edit edit;
  edit.stage=stage;
  for (const auto& parent:before) edit.inputs.push_back(parent.key);
  for (std::size_t i=0;i<after.size();++i) {
    after[i].key=nextKey++;
    // Store the value seen when the owner reads back its binary64 weight
    // correction. A later pass in this cell consumes that same value.
    after[i].w=(after[i].w/cell.base)*cell.base;
    if (i<parents.size()) work[parents[i]]=after[i];
    else work.push_back(after[i]);
  }
  edit.outputs=std::move(after);
  plan.edits.push_back(std::move(edit));
  return true;
}

double SpatialOffset(const KernelInput& input,Stage stage) {
  const auto& policy=input.policy;
  const auto& target=input.target;
  const double h=input.cell.high[0]-input.cell.low[0];
  if (policy.targetPolicy==TargetPolicy::ConstantVolume)
    return 0.1*h/std::max(1.0,std::cbrt(target.nominal));
  if (stage==Stage::Heavy && policy.targetPolicy==TargetPolicy::Interface)
    return 4.0*h/std::sqrt(target.nominal);
  const double ordinary=0.1*h/std::round(std::cbrt(policy.baseParticlesPerCell));
  return stage==Stage::Split && target.raised ? ordinary/2 : ordinary;
}

void SpatialSplits(const KernelInput& input,Stage stage,const Indices& parents,
                   Work& work,RecordKey& nextKey,CellPlan& plan,PhaseSpaceTrace* trace) {
  const auto& cell=input.cell;
  const double offset=SpatialOffset(input,stage);
  Vec lower{},upper{};
  for (unsigned d=0;d<3;++d) {
    const double inset=positionInset*(cell.high[d]-cell.low[d]);
    lower[d]=std::max(cell.low[d]+inset,std::nextafter(cell.low[d],cell.high[d]));
    upper[d]=std::min(cell.high[d]-inset,std::nextafter(cell.high[d],cell.low[d]));
    if (lower[d]>upper[d]) {
      plan.refusals["unrepresentable position inset"]+=parents.size();
      return;
    }
  }
  for (const auto i:parents) {
    const Record parent=work[i];
    Work children={parent,parent};
    const auto velocity=ReferenceVelocity(parent,cell.referenceVelocityPerUnit);
    const double speed2=SquaredLength(velocity);
    const long double speed=std::isfinite(speed2) ? std::sqrt(speed2) :
      std::hypot(static_cast<long double>(velocity[0]),static_cast<long double>(velocity[1]),
                 static_cast<long double>(velocity[2]));
    const long double multiplier=speed2<spatialSpeedSquaredFloor ? 0 : offset/speed;
    unsigned clipMask=0;
    for (unsigned child=0;child<2;++child) {
      children[child].w=parent.w/2;
      for (unsigned d=0;d<3;++d) {
        const double shift=static_cast<double>(multiplier*velocity[d]);
        const double desired=child==0 ? parent.x[d]-shift : parent.x[d]+shift;
        const double shifted=std::clamp(desired,lower[d],upper[d]);
        if (desired!=shifted) clipMask|=1u<<(3*child+d);
        children[child].x[d]=shifted;
      }
    }
    if (AcceptSplit(stage,{i},{parent},std::move(children),cell,work,nextKey,plan) && trace)
      trace->SpatialClips(stage,parent.key,clipMask);
    if (!plan.error.empty()) return;
  }
}

using WideVec=std::array<long double,3>;

// Use one pre-tuple center to evaluate both energies. A cold drifting
// population becomes storage-limited when half-ULP uncertainty exceeds
// the ordinary relative gate. Use that propagated uncertainty only for
// this centered-energy check. CheckTuple separately tests the lab moments.
bool ResolvedCenteredEnergy(const Work& before,const Work& after,const WideVec& center,double base,
                            bool permitVelocityRounding) {
  const auto energy=[&](const Work& records,bool stored) {
    long double total=0, uncertainty=0;
    for (const auto& p:records) {
      const double weight=stored ? (p.w/base)*base : p.w;
      for (unsigned d=0;d<3;++d) {
        const long double distance=static_cast<long double>(p.v[d])-center[d];
        const double magnitude=std::fabs(p.v[d]);
        const auto next=std::nextafter(magnitude,std::numeric_limits<double>::infinity());
        const auto previous=std::nextafter(magnitude,0.0);
        const long double halfUlp=std::isfinite(next)
          ? (static_cast<long double>(next)-magnitude)/2
          : (static_cast<long double>(magnitude)-previous)/2;
        total+=weight*distance*distance;
        uncertainty+=weight*halfUlp*(2*std::fabs(distance)+halfUlp);
      }
    }
    return std::make_pair(total,uncertainty);
  };
  const auto old=energy(before,false);
  const auto updated=energy(after,true);
  const auto ordinary=momentTolerance*(old.first+updated.first);
  const auto floor=permitVelocityRounding ? old.second+updated.second : 0;
  return std::fabs(old.first-updated.first)<=std::max(ordinary,floor);
}

double Draw(DrawSource& source,Stage stage,std::uint64_t group,std::uint64_t attempt,
            std::uint64_t ordinal) {
  const double value=source.Uniform(stage,group,attempt,ordinal);
  if (!(value>=0 && value<1)) throw std::runtime_error("phase-space draw is outside [0,1)");
  return value;
}

void VelocitySplits(const CellView& cell,Stage stage,Indices members,Work& work,
                    RecordKey& nextKey,DrawSource& draws,CellPlan& plan,PhaseSpaceTrace* trace) {
  if (members.empty()) return;
  if (members.size()==1) {
    Refuse(plan,"unpaired_tail");
    return;
  }
  const double units=cell.referenceVelocityPerUnit;
  Vec low=ReferenceVelocity(work[members.front()],units), high=low;
  for (const auto i:members) {
    const auto v=ReferenceVelocity(work[i],units);
    for (unsigned d=0;d<3;++d) {
      low[d]=std::min(low[d],v[d]);
      high[d]=std::max(high[d],v[d]);
    }
  }
  double maxSpan=0;
  for (unsigned d=0;d<3;++d) {
    const double scale=0.5*(std::fabs(high[d])+std::fabs(low[d]));
    const double margin=1e-3*std::max(high[d]-low[d],1e-6*scale);
    low[d]-=margin;
    high[d]+=margin;
    maxSpan=std::max(maxSpan,high[d]-low[d]);
  }
  const double width=maxSpan==0 ? 1e-9 : maxSpan/mortonBins;
  const double inverseWidth=1/width;
  if (!std::isfinite(width) || !std::isfinite(inverseWidth)) {
    plan.error="unrepresentable velocity split width";
    return;
  }
  std::vector<std::pair<std::size_t,unsigned>> order;
  order.reserve(members.size());
  for (const auto i:members) {
    const auto v=ReferenceVelocity(work[i],units);
    std::array<int,3> bin{};
    for (unsigned d=0;d<3;++d) bin[d]=Bin(v[d],low[d],inverseWidth,mortonBins);
    const auto key=Morton(bin);
    if (trace) trace->VelocityBin(stage,work[i].key,bin,key);
    order.emplace_back(i,key);
  }
  std::stable_sort(order.begin(),order.end(),[](const auto& a,const auto& b) {return a.second<b.second;});
  for (std::size_t i=0;i<order.size();++i) members[i]=order[i].first;
  Trace(trace,stage,PhaseSpaceSelection::VelocityOrder,0,0,work,members);

  if (members.size()%2!=0) Refuse(plan,"unpaired_tail");
  for (std::size_t pair=0;pair<members.size()/2;++pair) {
    const Indices parents={members[2*pair],members[2*pair+1]};
    Trace(trace,stage,PhaseSpaceSelection::VelocityPair,pair,0,work,parents);
    const Record first=work[parents[0]], second=work[parents[1]];
    const auto v1=ReferenceVelocity(first,units), v2=ReferenceVelocity(second,units);
    const double separation=std::sqrt(SquaredLength({v1[0]-v2[0],v1[1]-v2[1],v1[2]-v2[2]}));
    if (separation/width>2) {
      Refuse(plan,"velocity_separation");
      continue;
    }
    if (separation<pairSpeedFloor) {
      Refuse(plan,"identical_velocity");
      continue;
    }
    const long double total=static_cast<long double>(first.w)+second.w;
    const long double q1=first.w/total, q2=second.w/total;
    WideVec delta{},center{};
    for (unsigned d=0;d<3;++d) {
      delta[d]=static_cast<long double>(first.v[d])-second.v[d];
      center[d]=second.v[d]+q1*delta[d];
    }
    // The weighted variance of a two-point distribution is p(1-p)|dv|².
    // This form resolves cold spread without subtracting drift energy.
    const long double factor=std::sqrt(q1*q2);
    const long double amplitude=factor*std::hypot(delta[0],delta[1],delta[2]);
    const long double longitude=twoPi*Draw(draws,stage,pair,0,0);
    const long double cosine=2*static_cast<long double>(Draw(draws,stage,pair,0,1))-1;
    const long double sine=std::sqrt((1-cosine)*(1+cosine));
    const WideVec direction={sine*std::cos(longitude),sine*std::sin(longitude),cosine};
    Work children={first,second,first,second};
    for (unsigned d=0;d<3;++d) {
      children[0].v[d]=static_cast<double>(center[d]+factor*delta[d]);
      children[1].v[d]=static_cast<double>(center[d]-factor*delta[d]);
      children[2].v[d]=static_cast<double>(center[d]+amplitude*direction[d]);
      children[3].v[d]=static_cast<double>(center[d]-amplitude*direction[d]);
    }
    for (auto& child:children) child.w=static_cast<double>(total/4);
    const Work before={first,second};
    if (!ResolvedCenteredEnergy(before,children,center,cell.base,true)) {
      Refuse(plan,"centered_energy");
      continue;
    }
    AcceptSplit(stage,parents,before,std::move(children),cell,work,nextKey,plan);
    if (!plan.error.empty()) return;
  }
}

void RunSplit(const KernelInput& input,Stage stage,const Indices& candidates,Work& work,
              RecordKey& nextKey,DrawSource& draws,CellPlan& plan,PhaseSpaceTrace* trace) {
  Trace(trace,stage,PhaseSpaceSelection::Candidates,0,0,work,candidates);
  if (input.policy.splitMethod==SplitMethod::Spatial)
    SpatialSplits(input,stage,candidates,work,nextKey,plan,trace);
  else
    VelocitySplits(input.cell,stage,candidates,work,nextKey,draws,plan,trace);
}

struct Point {
  Vec x{}, v{};
};

Point Centroid(const Work& work,const std::vector<Vec>& velocity,const Indices& population) {
  Point mean;
  for (const auto i:population)
    for (unsigned d=0;d<3;++d) {
      mean.x[d]+=work[i].x[d];
      mean.v[d]+=velocity[i][d];
    }
  for (unsigned d=0;d<3;++d) {
    mean.x[d]/=population.size();
    mean.v[d]/=population.size();
  }
  return mean;
}

double DistanceSquared(Point a,Point b,const Vec& inverseDx,double inverseThermalSpeed) {
  double position=0,velocity=0;
  for (unsigned d=0;d<3;++d) {
    const auto dx=(a.x[d]-b.x[d])*inverseDx[d];
    const auto dv=(a.v[d]-b.v[d])*inverseThermalSpeed;
    position+=dx*dx;
    velocity+=dv*dv;
  }
  return position+velocity;
}

Indices AccurateSelection(const Work& work,const std::vector<Vec>& velocity,Indices members,
                          const Vec& inverseDx,double inverseThermalSpeed,
                          std::uint64_t bin,PhaseSpaceTrace* trace) {
  auto mean=Centroid(work,velocity,members);
  const auto distance=[&](std::size_t i) {
    return DistanceSquared({work[i].x,velocity[i]},mean,inverseDx,inverseThermalSpeed);
  };
  NearOrder(members,distance,[](auto){return 0.0;},true);
  members.resize(accurateOld);
  Trace(trace,Stage::Merge,PhaseSpaceSelection::AccurateOrder,bin,0,work,members);
  mean=Centroid(work,velocity,members);
  for (const auto i:members)
    if (std::sqrt(distance(i))>proximityLimit) return {};

  std::pair<std::size_t,std::size_t> closest{0,1};
  double smallest=std::numeric_limits<double>::infinity();
  for (std::size_t i=0;i<members.size();++i)
    for (std::size_t j=i+1;j<members.size();++j) {
      const auto first=members[i], second=members[j];
      const double d=DistanceSquared({work[first].x,velocity[first]},
        {work[second].x,velocity[second]},inverseDx,inverseThermalSpeed);
      if (d<smallest) {
        smallest=d;
        closest={i,j};
      }
    }
  // The lighter member is removed. Only a weight which exceeds the
  // relative tolerance can override the first member of a tied pair.
  const auto [i,j]=closest;
  const auto removed=work[members[i]].w>(1+relativeTie)*work[members[j]].w ? j : i;
  std::swap(members[removed],members.back());
  return members;
}

Indices FastSelection(const Policy& policy,const Work& work,Indices& available,
                      std::size_t count,std::uint64_t bin,unsigned attempt,
                      DrawSource& draws,PhaseSpaceTrace* trace) {
  NearOrder(available,[&](auto i){return work[i].w;},[&](auto i){return work[i].x[0];},true);
  Trace(trace,Stage::Merge,PhaseSpaceSelection::FastWeightOrder,bin,attempt,work,available);
  Indices light;
  if (policy.mergeLight) {
    light.assign(available.begin(),available.begin()+count);
    const auto compare=[&](auto i,auto j){return work[i].w<work[j].w;};
    const auto lowHigh=std::minmax_element(light.begin(),light.end(),compare);
    if (work[*lowHigh.second].w/work[*lowHigh.first].w>policy.lightRatioMax) return {};
  }
  auto& order=policy.mergeLight ? light : available;
  // The comparison permutation always swaps the last unplaced index
  // with a strictly earlier one. The uniform stream stays explicit.
  std::uint64_t ordinal=0;
  for (std::size_t i=order.size()-1;i>0;--i) {
    const auto swapWith=static_cast<std::size_t>(Draw(draws,Stage::Merge,bin,attempt,ordinal++)*i);
    std::swap(order[i],order[swapWith]);
  }
  return {order.begin(),order.begin()+count};
}

// Unlike a velocity-bin search this sweep needs sixteen independent sites
// to span the eight spatial and four or six kinetic constraints. Randomize only
// within the already validated physical leaf and species. Always shuffle
// the full eligible set so an initially stratified load does not propose
// only coplanar tuples. An accepted tuple consumes all sixteen originals
// for this push. A failed group and any tail can mix again in a later try.
// No retry depends on which of the two valid directions the draw selected.
void ChargeSweep(const KernelInput& input,Work& work,RecordKey& nextKey,
                 DrawSource& draws,CellPlan& plan,PhaseSpaceTrace* trace) {
  const auto& p=input.policy;
  const auto count=std::size_t(p.mergeOld);
  const double ratio=p.mergeRatioMax*p.mergeOld/p.mergeNew;
  auto available=All(work.size());
  std::vector<bool> consumed(work.size(),false);
  Work survivors;
  for(int attempt=0;attempt<p.mergeTries && available.size()>=count;++attempt) {
    // Fisher-Yates permits an index to stay put. Group zero is reserved
    // for these permutation draws. The endpoint variate has a distinct
    // nonzero group and is independent of slot addresses and MPI owners.
    for(std::size_t n=available.size();n>1;--n) {
      const auto j=std::size_t(n*Draw(draws,Stage::Merge,0,attempt,available.size()-n));
      std::swap(available[n-1],available[j]);
    }
    for(std::size_t first=0;first+count<=available.size();first+=count) {
      const auto group=1+first/count;
      Work old;
      old.reserve(count);
      for(std::size_t k=0;k<count;++k) old.push_back(work[available[first+k]]);
      if(trace) Trace(trace,Stage::Merge,PhaseSpaceSelection::MergeGroup,group,attempt,
                      work,Indices(available.begin()+first,available.begin()+first+count));
      const double draw=Draw(draws,Stage::Merge,group,attempt,0);
      const auto result=p.mergeMethod==MergeMethod::ChargeDiagonal
        ? SolveChargeDiagonalWeights(old,input.cell,ratio,draw)
        : SolveChargeWeights(old,input.cell,ratio,draw);
      if(trace) trace->MergeDecision(group,attempt,result.error);
      if(!result) {
        Refuse(plan,result.error);
        continue;
      }
      Edit edit;
      edit.stage=Stage::Merge;
      RecordKey removed=0;
      // A slot carries history and observation lineage in addition to x,v.
      // Put the deleted input LAST. Then every output overwrites its own
      // original slot and no surviving trajectory inherits another ID.
      for(std::size_t k=0;k<count;++k) {
        consumed[available[first+k]]=true;
        if(!result.weights[k]) {removed=old[k].key; continue;}
        edit.inputs.push_back(old[k].key);
        Record record=old[k];
        record.w=result.weights[k];
        record.key=nextKey++; // Plan has reserved the entire key interval
        edit.outputs.push_back(record);
        survivors.push_back(record);
      }
      edit.inputs.push_back(removed);
      plan.edits.push_back(std::move(edit));
    }
    available.erase(std::remove_if(available.begin(),available.end(),
                    [&](auto i){return consumed[i];}),available.end());
  }
  for(std::size_t i=0;i<work.size();++i) if(!consumed[i]) survivors.push_back(work[i]);
  work.swap(survivors);
}

void Merge(const KernelInput& input,Work& work,RecordKey& nextKey,
           DrawSource& draws,CellPlan& plan,PhaseSpaceTrace* trace) {
  if(ChargeConstrained(input.policy.mergeMethod))
    return ChargeSweep(input,work,nextKey,draws,plan,trace);
  const bool fast=input.policy.mergeMethod==MergeMethod::Fast;
  const auto ordered=LocationOrder(work);
  const double radius=fast ? 2 : 1;
  const double root=std::pow(static_cast<double>(work.size()),1.0/3.0);
  const int count=fast ? 2*static_cast<int>(std::ceil(0.5*root)) : static_cast<int>(std::ceil(0.8*root));
  if (count<3) {
    Refuse(plan,"merge_grid_too_small");
    return;
  }

  std::vector<Vec> velocity(work.size());
  Vec bulk{};
  for (const auto i:ordered) {
    velocity[i]=ReferenceVelocity(work[i],input.cell.referenceVelocityPerUnit);
    for (unsigned d=0;d<3;++d) bulk[d]+=velocity[i][d];
  }
  for (auto& v:bulk) v/=work.size();
  double sum=0;
  for (const auto i:ordered)
    for (unsigned d=0;d<3;++d) {
      const double deviation=velocity[i][d]-bulk[d];
      sum+=deviation*deviation;
    }

  // Thermal scale is unweighted for binning. Solver weights enter only
  // after the selector settles a set of original phase-space points.
  const double thermal=std::sqrt(sum/work.size());
  const double width=2*radius*thermal/count;
  if (!std::isfinite(width)) {
    plan.error="nonfinite phase-space merge width";
    return;
  }
  const double inverseWidth=width<mergeSpeedFloor ? 0 : 1/width;
  const double inverseThermal=thermal<mergeSpeedFloor ? 0 : 1/(0.5*thermal);
  Vec low{},high{},inverseDx{};
  for (unsigned d=0;d<3;++d) {
    const double shift=(Draw(draws,Stage::Merge,0,0,d)-0.5)*width;
    low[d]=-radius*thermal+bulk[d]+shift;
    high[d]=radius*thermal+bulk[d]+shift;
    inverseDx[d]=1/(input.cell.high[d]-input.cell.low[d]);
  }
  if (trace) trace->MergeGrid(count,width,bulk,low,high);

  // Sparsely store occupied bins in x/y/z traversal order. An eligible
  // original can occur in several overlap bins but can participate once.
  std::map<std::uint64_t,Indices> bins;
  for (const auto i:ordered) {
    const auto& v=velocity[i];
    if (v[0]<low[0] || v[0]>high[0] || v[1]<low[1] || v[1]>high[1] || v[2]<low[2] || v[2]>high[2]) {
      Refuse(plan,"merge_outside");
      continue;
    }
    std::array<int,3> nominal{};
    for (unsigned d=0;d<3;++d) nominal[d]=Bin(v[d],low[d],inverseWidth,count);
    for (int x=std::max(0,nominal[0]-1);x<=std::min(count-1,nominal[0]+1);++x)
      for (int y=std::max(0,nominal[1]-1);y<=std::min(count-1,nominal[1]+1);++y)
        for (int z=std::max(0,nominal[2]-1);z<=std::min(count-1,nominal[2]+1);++z) {
          const std::array<int,3> corner={x,y,z};
          bool inside=true;
          for (unsigned d=0;d<3;++d)
            if (v[d]<low[d]+(corner[d]-mergeOverlap)*width ||
                v[d]>low[d]+(corner[d]+1+mergeOverlap)*width) inside=false;
          if (inside) bins[1+(static_cast<std::uint64_t>(x)*count+y)*count+z].push_back(i);
        }
  }

  const int desiredOld=fast ? input.policy.mergeOld : accurateOld;
  const int survivors=fast ? input.policy.mergeNew : accurateNew;
  const int tries=fast ? input.policy.mergeTries : 1;
  Work replacements;
  std::vector<bool> consumed(work.size(),false);
  for (auto& [bin,members]:bins) {
    Trace(trace,Stage::Merge,PhaseSpaceSelection::MergeBin,bin,0,work,members);
    members.erase(std::remove_if(members.begin(),members.end(),[&](auto i){return consumed[i];}),members.end());
    const auto oldCount=std::min<std::size_t>(desiredOld,members.size());
    if (oldCount<=static_cast<std::size_t>(survivors)) continue;

    for (int attempt=0;attempt<tries;++attempt) {
      const auto group=fast ? FastSelection(input.policy,work,members,oldCount,bin,attempt,draws,trace)
        : AccurateSelection(work,velocity,members,inverseDx,inverseThermal,bin,trace);
      if (group.empty()) {
        const std::string reason=fast ? "light_ratio" : "merge_proximity";
        Refuse(plan,reason);
        if (trace) trace->MergeDecision(bin,attempt,reason);
        continue;
      }
      Trace(trace,Stage::Merge,PhaseSpaceSelection::MergeGroup,bin,attempt,work,group);
      Work old;
      old.reserve(group.size());
      for (const auto i:group) old.push_back(work[i]);
      const double ratio=fast ? static_cast<double>(oldCount)/survivors*input.policy.mergeRatioMax : 0;
      const auto solved=SolveWeights(old,survivors,ratio,input.cell.base);
      if (!solved) {
        Refuse(plan,solved.error);
        if (trace) trace->MergeDecision(bin,attempt,solved.error);
        continue;
      }
      Work after(old.begin(),old.begin()+survivors);
      for (int i=0;i<survivors;++i) after[i].w=solved.weights[i];
      WideVec center{};
      long double total=0;
      for (const auto& p:old) {
        total+=p.w;
        for (unsigned d=0;d<3;++d)
          center[d]+=p.w*(static_cast<long double>(p.v[d])-old.front().v[d]);
      }
      for (unsigned d=0;d<3;++d) center[d]=old.front().v[d]+center[d]/total;
      if (!ResolvedCenteredEnergy(old,after,center,input.cell.base,false)) {
        Refuse(plan,"centered_energy");
        if (trace) trace->MergeDecision(bin,attempt,"centered_energy");
        continue;
      }

      if (static_cast<std::size_t>(survivors)>std::numeric_limits<RecordKey>::max()-nextKey) {
        plan.error="phase-space output key overflow";
        return;
      }
      Edit edit;
      edit.stage=Stage::Merge;
      for (const auto i:group) {
        edit.inputs.push_back(work[i].key);
        consumed[i]=true;
      }
      for (auto& result:after) {
        result.key=nextKey++;
        result.w=(result.w/input.cell.base)*input.cell.base;
        edit.outputs.push_back(result);
        replacements.push_back(result);
      }
      plan.edits.push_back(std::move(edit));
      if (trace) trace->MergeDecision(bin,attempt,{});
      break;
    }
  }

  // Keep the physical census of the new versions for the caller. No new
  // survivor was present in any bin during this sweep.
  std::size_t position=0;
  for (std::size_t i=0;i<work.size();++i)
    if (!consumed[i]) work[position++]=work[i];
  work.resize(position);
  work.insert(work.end(),replacements.begin(),replacements.end());
}

} // namespace

void PlanPhaseSpace(const KernelInput& input,Work& work,RecordKey& nextKey,
                    DrawSource& draws,CellPlan& plan) {
  auto* trace=dynamic_cast<PhaseSpaceTrace*>(&draws);
  const auto& policy=input.policy;
  const auto& target=input.target;
  for (const auto& p:work)
    for (const auto velocity:ReferenceVelocity(p,input.cell.referenceVelocityPerUnit))
      if (!std::isfinite(velocity)) {
        plan.error="unrepresentable reference velocity";
        return;
      }

  if (policy.splitting() && input.allowSplit && policy.maxWeightRatio>1 && !work.empty()) {
    double total=0;
    for (const auto& p:work) total+=p.w;
    const double divisor=policy.targetPolicy==TargetPolicy::Level
      ? std::min(static_cast<double>(work.size()),std::max(1.0,target.nominal)) : target.nominal;
    const double cutoff=(total/divisor)*policy.maxWeightRatio;
    if (!std::isfinite(cutoff)) {
      plan.error="nonfinite phase-space heavy-weight cutoff";
      return;
    }
    auto candidates=LocationOrder(work);
    candidates.erase(std::remove_if(candidates.begin(),candidates.end(),
                                  [&](auto i){return work[i].w<cutoff;}),candidates.end());
    RunSplit(input,Stage::Heavy,candidates,work,nextKey,draws,plan,trace);
    if (!plan.error.empty()) return;
  }
  plan.afterHeavy=work.size();

  if (policy.splitting() && input.allowSplit && !work.empty() &&
      work.size()<=static_cast<std::size_t>(target.splitMax) &&
      work.size()<static_cast<std::size_t>(target.splitGoal)) {
    auto candidates=LocationOrder(work);
    NearOrder(candidates,[&](auto i){return work[i].w;},[&](auto i){return work[i].x[0];},false);
    candidates.resize(std::min(work.size(),static_cast<std::size_t>(target.splitGoal)-work.size()));
    RunSplit(input,Stage::Split,candidates,work,nextKey,draws,plan,trace);
    if (!plan.error.empty()) return;
  }
  plan.afterSplit=work.size();

  if (policy.merging() && !work.empty() && work.size()>static_cast<std::size_t>(target.mergeMax))
    Merge(input,work,nextKey,draws,plan,trace);
  plan.afterMerge=work.size();
}
}
