#include "population_amps.h"
#include "population_draws.h"
#include "population_weights.h"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <list>

namespace PIC::ParticlePopulation {
namespace {

constexpr int LegacyBins[]{10,5,2,1};
constexpr int LocalBins[]{10,5};
constexpr int PairBins[]{10,8,6,4,2,1};
constexpr int Octants=8;
constexpr int MaximumVelocityBins=10*10*10;
constexpr double VelocityPadding=0.01;
constexpr double ZeroWidth=1.0e-6; // In the stored velocity units.
constexpr double SplitWeightFloor=1.0e-4;
constexpr double SplitSpeedRatio=0.2;
constexpr double Pi=3.141592653589793238462643383279502884;

struct VelocityRange {
  Vec low,high;
};

VelocityRange GetVelocityRange(const Work& work) {
  VelocityRange range{work.front().v,work.front().v};
  for (const auto& particle:work) {
    for (int d=0;d<3;++d) {
      if (particle.v[d]<range.low[d]) range.low[d]=particle.v[d];
      if (particle.v[d]>range.high[d]) range.high[d]=particle.v[d];
    }
  }
  for (int d=0;d<3;++d) {
    const double margin=VelocityPadding*(range.high[d]-range.low[d]);
    range.low[d]-=margin;
    range.high[d]+=margin;
  }
  return range;
}

int VelocityBin(const Vec& v,const Vec& low,const Vec& width,int n) {
  int index[3]{};
  for (int d=0;d<3;++d) {
    const double coordinate=(v[d]-low[d])/width[d];
    // Check the ratio before integer conversion. A reconstructed survivor
    // can leave the initial range and must be clamped at the next partition.
    if (std::isnan(coordinate)) return -1;
    if (coordinate>=n) index[d]=n-1;
    else if (coordinate>0.0) index[d]=static_cast<int>(coordinate);
  }
  return index[0]+n*(index[1]+n*index[2]);
}

int Octant(const Vec& x,const Vec& midplane) {
  int octant=0;
  for (int d=0;d<3;++d) {
    if (x[d]>=midplane[d]) octant|=1<<d;
  }
  return octant;
}

double Speed(const Vec& v) {
  return std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
}

const char* SplitPair(const AmpsTuple& before,AmpsTuple& after,bool legacyZeroSpeed) {
  const auto& a=before.records[0];
  const auto& b=before.records[1];
  const double w=a.w+b.w;
  Vec mean{};
  for (int d=0;d<3;++d) mean[d]=(a.w*a.v[d]+b.w*b.v[d])/w;

  // Evaluate the historical directional filter in the stored velocity
  // frame. Applying a bulk drift subtraction changes which pairs qualify.
  const double denominator=Speed(a.v)+Speed(b.v);
  if (!legacyZeroSpeed && denominator==0.0) return "pair-undefined-speed-ratio";
  if (2.0*Speed(mean)/denominator<SplitSpeedRatio) return "pair-speed-ratio";

  after=before;
  after.size=3;
  after.records[2]=a;
  after.records[0].w=2.0/3.0*a.w;
  after.records[1].w=2.0/3.0*b.w;
  after.records[2].w=1.0/3.0*w;

  // The two parents keep 2/3 of their weight and the third moves with the
  // weighted mean. Scaling each parent's centered velocity by sqrt(3/2)
  // restores the centered energy while leaving net centered momentum zero.
  const double alpha=std::sqrt(3.0/2.0);
  for (int d=0;d<3;++d) {
    const double u1=a.v[d]-mean[d],u2=b.v[d]-mean[d];
    after.records[0].v[d]=alpha*u1+mean[d];
    after.records[1].v[d]=alpha*u2+mean[d];
  }
  after.records[2].v=mean;
  return nullptr;
}

void MergeTriplet(const AmpsTuple& before,AmpsTuple& after,bool fieldLine,
    const AmpsDraw& draw,std::uint64_t group,std::uint64_t attempt) {
  const auto& a=before.records[0];
  const auto& b=before.records[1];
  const auto& c=before.records[2];
  const double w=a.w+b.w+c.w;
  Vec mean{};
  for (int d=0;d<3;++d) {
    const double momentum=a.w*a.v[d]+b.w*b.v[d]+c.w*c.v[d];
    mean[d]=momentum/w;
  }

  // Two equal weights at mean +/- delta conserve the input momentum. To
  // conserve translational energy, |delta|^2 must equal the weighted
  // central second moment. Form it directly for cold particles on a
  // large drift, where subtracting two raw second moments loses the spread.
  double variance=0.0;
  for (int d=0;d<3;++d) {
    const double u1=a.v[d]-mean[d],u2=b.v[d]-mean[d],u3=c.v[d]-mean[d];
    variance+=(a.w*u1*u1+b.w*u2*u2+c.w*u3*u3)/w;
  }
  const double magnitude=std::sqrt(variance);

  const auto random=draw(group,attempt);
  const double theta=std::acos(1.0-2.0*random[0]);
  const double phi=2.0*Pi*random[1];
  const double sinTheta=std::sin(theta);
  Vec delta{};
  if (fieldLine) {
    // Still consume both draws. The legacy field-line representation
    // distributes the centered speed in the two stored velocity coordinates.
    delta={magnitude*std::cos(phi),magnitude*std::sin(phi),0.0};
  }
  else {
    delta={magnitude*sinTheta*std::cos(phi),magnitude*sinTheta*std::sin(phi),
        magnitude*std::cos(theta)};
  }
  after=before;
  after.size=2;
  after.records[0].w=after.records[1].w=w*0.5;
  for (int d=0;d<3;++d) {
    after.records[0].v[d]=mean[d]+delta[d];
    after.records[1].v[d]=mean[d]-delta[d];
  }
}

struct Bin {
  std::list<std::size_t> members;
  std::size_t priority=0;
  std::uint64_t drawGroup=0;
  std::uint64_t attempts=0;
};

using Refusals=std::map<std::string,std::size_t>;

void Count(Refusals* refusals,const char* reason,std::size_t n=1) {
  if (refusals && n) (*refusals)[reason]+=n;
}

void InsertByWeight(Bin& bin,const Work& work,std::size_t member,bool merging) {
  // Equal weights retain stable discovery order, including survivors in
  // the same bin. Newly created entries go after all existing equal weights.
  const auto pos=std::find_if(bin.members.begin(),bin.members.end(),
      [&](std::size_t other) {
        return merging ? work[other].w>work[member].w
                       : work[other].w<work[member].w;
      });
  bin.members.insert(pos,member);
}

void ReorderFirstBin(std::list<Bin*>& ordered,bool merging) {
  const auto first=ordered.begin();
  const auto higherPriority=[=](const Bin* a,const Bin* b) {
    return merging ? a->priority>b->priority : a->priority<b->priority;
  };
  auto next=std::next(first);
  if (next==ordered.end() || !higherPriority(*next,*first)) return;
  do ++next;
  while (next!=ordered.end() && higherPriority(*next,*first));
  ordered.splice(next,ordered,first);
}

}

Vec AmpsMeanPosition(const AmpsTuple& tuple) {
  Vec sum{};
  double weight=0.0;
  for (std::size_t i=0;i<tuple.size;++i) {
    const auto& p=tuple.records[i];
    weight+=p.w;
    for (int d=0;d<3;++d) sum[d]+=p.w*p.x[d];
  }
  for (double& x:sum) x/=weight;
  return sum;
}

std::string SweepAmps(Work& work,const AmpsSweep& sweep,const AmpsAccept& accept,
    const AmpsDraw& draw,Refusals* refusals) {
  if (sweep.goal<1) return {};
  const bool merging=sweep.search!=AmpsSearch::Pair;
  const bool local=sweep.search==AmpsSearch::LocalTriplet;
  const bool disjoint=local || sweep.search==AmpsSearch::VelocityFloorTriplet;
  const std::size_t tupleSize=merging ? 3 : 2;
  const std::size_t goal=sweep.goal;
  std::size_t active=work.size();
  const auto needsTuple=[&]() {return merging ? active>goal : active<goal;};
  if (!needsTuple()) return {};
  if (active<tupleSize) {
    Count(refusals,merging ? "short-triplet-list" : "short-pair-list");
    if (merging) Count(refusals,"unresolved-excess",active-goal);
    else Count(refusals,"unresolved-deficit",goal-active);
    return {};
  }
  if (!accept || (merging && !draw)) return "missing AMPS tuple callback";

  const VelocityRange range=GetVelocityRange(work);
  for (int d=0;d<3;++d) {
    if (!std::isfinite(range.high[d]-range.low[d])) return "velocity-range-overflow";
  }
  double minimumWeight=0.0;
  if (!merging) {
    const auto heaviest=std::max_element(work.begin(),work.end(),
        [](const Record& a,const Record& b) {return a.w<b.w;});
    minimumWeight=SplitWeightFloor*heaviest->w;
  }

  const int* partitions=PairBins;
  std::size_t partitionCount=std::size(PairBins);
  if (merging) {
    partitions=disjoint ? LocalBins : LegacyBins;
    partitionCount=disjoint ? std::size(LocalBins) : std::size(LegacyBins);
  }
  std::vector<bool> removed(merging ? work.size() : 0);
  std::vector<bool> consumed(disjoint ? work.size() : 0);
  const int nOctants=local ? Octants : 1;

  for (std::size_t pass=0;pass<partitionCount && needsTuple();++pass) {
    const int n=partitions[pass];
    Vec width{};
    for (int d=0;d<3;++d) {
      width[d]=(range.high[d]-range.low[d])/n;
      if (width[d]==0.0) width[d]=ZeroWidth;
    }

    std::vector<Bin> bins(n*n*n*nOctants);
    for (std::size_t i=0;i<work.size();++i) {
      if (disjoint && consumed[i]) {
        Count(refusals,"prior-participation");
        continue;
      }
      if (merging && removed[i]) continue;
      const auto& p=work[i];
      if (!merging && p.w<minimumWeight) {
        Count(refusals,"pair-low-weight");
        continue;
      }
      const int velocity=VelocityBin(p.v,range.low,width,n);
      if (velocity<0) return "invalid-velocity-bin";
      const int octant=local ? Octant(p.x,sweep.midplane) : 0;
      bins[velocity*nOctants+octant].members.push_back(i);
    }

    // Count records that cannot form a tuple at this partition. A record
    // refused on the finer partition may be reconsidered on a coarser one.
    for (std::size_t i=0;i<bins.size();i+=nOctants) {
      std::size_t occupancy=0;
      for (int j=0;j<nOctants;++j) occupancy+=bins[i+j].members.size();
      if (occupancy<tupleSize) Count(refusals,"velocity-bin",occupancy);
      else if (local) {
        for (int j=0;j<nOctants;++j) {
          const auto inOctant=bins[i+j].members.size();
          if (inOctant<tupleSize) Count(refusals,"spatial-octant",inOctant);
        }
      }
    }

    std::list<Bin*> ordered;
    for (std::size_t i=0;i<bins.size();++i) {
      auto& bin=bins[i];
      bin.priority=bin.members.size();
      if (bin.priority<tupleSize) continue;
      // Use the partition and flattened bin as the draw domain. Attempts
      // are local to that bin and are unaffected by priority-list reordering.
      bin.drawGroup=pass*MaximumVelocityBins*nOctants+i;
      if (bin.priority>=3) {
        // Historically a two-member split bin uses discovery order as-is.
        bin.members.sort([&](std::size_t a,std::size_t b) {
          return merging ? work[a].w<work[b].w : work[a].w>work[b].w;
        });
      }
      ordered.push_back(&bin);
    }
    ordered.sort([&](const Bin* a,const Bin* b) {
      return merging ? a->priority>b->priority : a->priority<b->priority;
    });

    while (!ordered.empty() && needsTuple()) {
      auto& bin=*ordered.front();
      if (bin.members.size()<tupleSize) {
        ordered.pop_front();
        continue;
      }
      std::array<std::size_t,3> slots{};
      AmpsTuple before,after;
      before.size=tupleSize;
      auto end=bin.members.begin();
      for (std::size_t i=0;i<tupleSize;++i) {
        slots[i]=*end++;
        before.records[i]=work[slots[i]];
      }

      if (merging) {
        MergeTriplet(before,after,sweep.fieldLine,draw,bin.drawGroup,bin.attempts++);
      }
      else if (const char* reason=SplitPair(before,after,sweep.legacyZeroSpeed)) {
        Count(refusals,reason);
        // The original search drops only the first candidate in this bin,
        // retaining its partner for the next attempt or a coarser partition.
        bin.members.pop_front();
        continue;
      }
      const auto position=AmpsMeanPosition(before);
      for (std::size_t i=0;i<after.size;++i) after.records[i].x=position;
      if (!accept(before,after)) {
        bin.members.pop_front();
        continue;
      }

      bin.members.erase(bin.members.begin(),end);
      work[slots[0]]=after.records[0];
      work[slots[1]]=after.records[1];
      if (merging) {
        removed[slots[2]]=true;
        --active;
        if (disjoint) {
          for (const auto slot:slots) consumed[slot]=true;
          bin.priority-=3;
        }
        else --bin.priority;
      }
      else {
        slots[2]=work.size();
        work.push_back(after.records[2]);
        ++active;
        ++bin.priority;
      }

      if (!disjoint) {
        // Legacy survivors and split children stay in their current bin
        // until the next rebin, even if their reconstructed velocities
        // cross a velocity-bin face during this partition.
        for (std::size_t i=0;i<after.size;++i) InsertByWeight(bin,work,slots[i],merging);
      }
      ReorderFirstBin(ordered,merging);
    }
  }

  if (merging) {
    std::size_t kept=0;
    for (std::size_t i=0;i<work.size();++i) {
      if (!removed[i]) work[kept++]=work[i];
    }
    work.resize(kept);
    if (active>goal) Count(refusals,"unresolved-excess",active-goal);
  }
  else if (active<goal) Count(refusals,"unresolved-deficit",goal-active);
  return {};
}

void PlanAmps(const KernelInput& input,Work& work,RecordKey& nextKey,
    DrawSource& draws,CellPlan& plan) {
  const auto& policy=input.policy;
  const auto& target=input.target;
  const auto run=[&](Stage stage,const AmpsSweep& sweep,const AmpsDraw& draw) {
    const auto accept=[&](const AmpsTuple& before,AmpsTuple& after) {
      const Work originals(before.records.begin(),before.records.begin()+before.size);
      Work outputs(after.records.begin(),after.records.begin()+after.size);
      // The exact solution for a common stored velocity has no centered
      // spread. Preserve that velocity down to the last bit for adaptive
      // tuples. A rounded weighted mean would otherwise create thermal
      // energy in a population whose pre-tuple centered energy is zero.
      const auto& common=originals.front().v;
      if (std::all_of(originals.begin()+1,originals.end(),
              [&](const Record& p) {return p.v==common;})) {
        for (auto& p:outputs) p.v=common;
      }
      for (const auto& p:outputs) {
        for (int d=0;d<3;++d) {
          if (!(input.cell.low[d]<=p.x[d] && p.x[d]<input.cell.high[d])) {
            ++plan.refusals["position-outside-cell"];
            return false;
          }
        }
      }
      if (const auto error=CheckTuple(originals,outputs,input.cell.base); !error.empty()) {
        ++plan.refusals[error];
        return false;
      }
      // The owner stores only the correction w/base. If this output is
      // used again in the sweep, it must contribute the represented weight
      // that a fresh read of the stored correction would return.
      bool weightChanged=false;
      for (auto& p:outputs) {
        const double represented=(p.w/input.cell.base)*input.cell.base;
        weightChanged=weightChanged || p.w!=represented;
        p.w=represented;
      }
      if (weightChanged) {
        if (const auto error=CheckTuple(originals,outputs,input.cell.base); !error.empty()) {
          ++plan.refusals[error];
          return false;
        }
      }
      Edit edit;
      edit.stage=stage;
      for (const auto& p:originals) edit.inputs.push_back(p.key);
      for (std::size_t i=0;i<outputs.size();++i) {
        outputs[i].key=nextKey++;
        after.records[i]=outputs[i];
      }
      edit.outputs=std::move(outputs);
      plan.edits.push_back(std::move(edit));
      return true;
    };
    plan.error=SweepAmps(work,sweep,accept,draw,&plan.refusals);
  };

  // The AMPS backend has no heavy-marker pass. The policy admits that pass
  // only for the phase-space backend. Split runs before the merge trigger.
  plan.afterHeavy=work.size();
  if (policy.splitting() && input.allowSplit && !work.empty() &&
      work.size()<=static_cast<std::size_t>(target.splitMax)) {
    run(Stage::Split,AmpsSweep{AmpsSearch::Pair,target.splitGoal},{});
  }
  plan.afterSplit=plan.afterMerge=work.size();
  if (!plan.error.empty() || !policy.merging() ||
      work.size()<=static_cast<std::size_t>(target.mergeMax)) return;

  AmpsSweep sweep;
  sweep.search=policy.locality==Locality::Local ? AmpsSearch::LocalTriplet
                                               : AmpsSearch::LegacyTriplet;
  sweep.goal=std::max(1,static_cast<int>(std::floor(target.nominal)));
  for (int d=0;d<3;++d) {
    sweep.midplane[d]=input.cell.low[d]+0.5*(input.cell.high[d]-input.cell.low[d]);
  }
  const auto draw=[&](std::uint64_t group,std::uint64_t attempt) {
    return std::array<double,2>{draws.Uniform(Stage::Merge,group,attempt,0),
                                draws.Uniform(Stage::Merge,group,attempt,1)};
  };
  run(Stage::Merge,sweep,draw);
  plan.afterMerge=work.size();
}

}
