#pragma once

// Offline particle-only replay. In the prescribed-field limit an ion's
// acceleration depends on q/m, x and v, not its statistical weight. A
// orbit-preserving merge only reweights and removes existing particles. Thus every
// trajectory needed for this particular counterfactual already occurs
// on the OFF tape. Follow the exact production mover and exchange records
// by persistent ID, including trajectories leaving a rank or terminating.
// Never match by nearest phase point, slot or order. Detect any position,
// velocity, sign or lineage change that invalidates this argument.
//
// This observation is not valid for splits, moves, thermalizing merges,
// self-consistent field feedback, weight-dependent forces, collision pairs
// or a feedback-regulated inlet. Do not extend it to any of those regimes.
#include "particle_population/population_charge.h"
#include "particle_population/population_policy.h"
#include "particle_population/population_weights.h"
#include <set>
#include <unordered_map>
#include <unordered_set>

namespace PIC::ParticlePopulation::Charge {
using Id=std::uint64_t;
using IdList=std::vector<Id>;


struct Orbit {
  int species;
  double base;
  double weight;
  Vec x{},v{};
  std::size_t leaf=0;
};

// OFF census validates transitions before using any edited histories.
// Production boundary births can cross a second face in the birth push
// without ever owning a slot. They have no lineage record. Record BOTH
// impulses and compare species counts and represented weights separately.
class OffTape {
  std::unordered_map<Id,Orbit> previous,next,inlet;
  std::unordered_set<Id> seen;
  std::set<std::pair<unsigned,Id>> events;
  std::array<std::int64_t,2> admitted{};
  std::array<Real,2> supplied{},gross{};
  bool launch=true;
public:
  std::size_t count() const {return previous.size();}
  const Orbit* Find(Id id) const {
    auto found=previous.find(id);
    return found==previous.end()?nullptr:&found->second;
  }
  void Event(unsigned rank,Id key,Id id,const std::string& kind,int s,double weight) {
    Require(!launch && s>=0 && s<2 && std::isfinite(weight) && weight>0,"invalid transport event");
    Require(events.insert({rank,key}).second,"duplicate transport event");
    const bool entering=kind=="in",leaving=kind=="out";
    Require(entering || leaving || kind=="hit","invalid transport type");
    Require(id!=0,"missing trajectory ID");
    if(entering) {
      Require(seen.insert(id).second,"recycled trajectory");
      inlet.emplace(id,Orbit{s,0,weight});
      ++admitted[s]; supplied[s]+=weight; gross[s]+=weight;
    } else {
      const auto rim=inlet.find(id);
      if(rim!=inlet.end()) {
        Require(leaving && rim->second.species==s && rim->second.weight==weight,"inconsistent rim exit");
        --admitted[s]; supplied[s]-=weight; gross[s]+=weight;
        inlet.erase(rim);
      } else {
        const auto found=previous.find(id);
        Require(found!=previous.end() && found->second.species==s && found->second.weight==weight,
                "stale contact or physical weight");
        previous.erase(found);
      }
    }
  }
  void Marker(Id id,const Record& p,double base,std::size_t leaf=0) {
    Require(id && p.w>0 && std::isfinite(p.w) && base>0 && std::isfinite(base) &&
            (p.species==0 || p.species==1),"invalid trajectory");
    Require(next.emplace(id,Orbit{p.species,base,p.w,p.x,p.v,leaf}).second,"duplicate trajectory");
    if(launch || p.arrival) {
      Require(!launch || !p.arrival,"arrival on launch");
      if(launch) Require(seen.insert(id).second,"recycled trajectory");
      else {
        const auto birth=inlet.find(id);
        Require(birth!=inlet.end() && birth->second.species==p.species &&
                std::abs(birth->second.weight-p.w)<=4*std::numeric_limits<double>::epsilon()*p.w,
                "missing or inconsistent inlet");
        inlet.erase(birth);
        --admitted[p.species];
        supplied[p.species]-=p.w;
        gross[p.species]+=p.w;
      }
    } else {
      const auto found=previous.find(id);
      Require(found!=previous.end() && found->second.species==p.species,"missing predecessor");
      // Equal bases or an exact power-of-two change preserve the stored
      // represented number bitwise. The legacy tape does not retain c,
      // so non-dyadic base changes are deliberately outside this audit.
      int exponent=0;
      const double ratio=found->second.base/base;
      Require(std::isfinite(ratio) && std::frexp(ratio,&exponent)==.5,
              "non-dyadic base change requires stored correction");
      Require(found->second.weight==p.w,"OFF transport changed stored weight");
      previous.erase(found);
    }
  }
  void Complete() {
    Require(previous.empty(),"trajectory lost without boundary event");
    Require(inlet.empty(),"undelivered inlet");
    for(unsigned s=0;s<2;++s) {
      Require(admitted[s]==0,"unbalanced inlet count");
      Require(std::abs(supplied[s])<=2.e-13L*gross[s],"unbalanced inlet weight");
    }
    previous.swap(next);
    launch=false;
    admitted={}; supplied={}; gross={}; events.clear();
  }
};

inline Policy ReplayPolicy(Scope scope,MergeMethod method) {
  Require(method==MergeMethod::Fast || method==MergeMethod::Charge || method==MergeMethod::ChargeDiagonal,
          "unsupported tape merge method");
  Policy p;
  p.backend=Backend::PhaseSpace;
  p.scope=scope;
  p.baseParticlesPerCell=27;
  p.mergeMethod=method;
  p.mergeOld=16;
  p.mergeNew=method==MergeMethod::Fast?10:15;
  p.mergeTries=3;
  p.mergeRatioMax=4;
  Require(ValidatePolicy(p).empty(),"invalid audit policy");
  return p;
}
struct Counts {
  std::uint64_t selected=0,attempts=0,groups=0,removed=0,refusals=0,draws=0;
  std::uint64_t ions=0,arrivals=0,deadHits=0,deadExits=0;
  Real weight=0;
};

// The commit path binds output j to input j's slot. Apply that same
// pairing to persistent IDs and reject trajectory changes before using
// an OFF orbit for a survivor. Charge can choose a different input to
// remove by ordering survivors ahead of it in the edit.
inline double OrbitCorrection(const Record& old,const Record& output,double base) {
  Require(output.x==old.x && output.v==old.v && output.species==old.species && !output.arrival,
          "orbit-changing edit cannot use fixed-field tape");
  const double correction=output.w/base;
  Require(correction>=1.e-50 && std::isfinite(correction),"unsafe storage conversion");
  return correction;
}

class MergeTape {
  struct State { double correction; double base; };
  // A zero correction is a tombstone until the OFF orbit terminates. This
  // is a scratch map only. No zero-weight marker can reach the planner.
  std::unordered_map<Id,State> changed;
  const Policy policy;
  const Target target;
  const bool evolving;
  const std::uint64_t randomSeed;
  // The external adapter writes electrons before ions. Selection and
  // keyed draws use actual PIC species IDs, which can have the opposite
  // order. Reusing the adapter index here would change every merge.
  const int ion;
public:
  MergeTape(Scope scope,bool evolves,std::uint64_t seed,int actualIon,
            MergeMethod method=MergeMethod::Fast):
    policy(ReplayPolicy(scope,method)),target(BuildTarget(policy,0,false)),
    evolving(evolves),randomSeed(seed),ion(actualIon) {Require(ion>=0,"unmapped PIC ion");}
  bool combined() const {return policy.scope==Scope::DownstreamLateralCoarse;}
  std::size_t modified() const {return changed.size();}
  // A tombstoned orbit contributes no later physical contact. Record this
  // fact for exposure audits. The continuity denominator always uses the
  // unedited OFF events, never the forecast's modified inventory.
  void Terminate(Id id,bool hit,Counts& counts) {
    if(!id) return;
    auto it=changed.find(id);
    if(it==changed.end()) return;
    if(!it->second.correction) ++(hit?counts.deadHits:counts.deadExits);
    changed.erase(it);
  }
  void Sweep(CellView cell,const IdList& ids,const Leaf& leaf,bool selected,std::uint64_t push,
             const Bound& chargeUnit,Counts& counts,Field& delta) {
    Require(ids.size()==cell.size && push>0,"invalid trajectory shape or clock");
    Require(!selected || cell.cell.level==0,"fine leaf accidentally selected");
    Work candidates;
    IdList lineage;
    if(selected) { ++counts.selected; candidates.reserve(cell.size); lineage.reserve(cell.size); }
    for(std::size_t i=0;i<cell.size;++i) {
      auto p=cell.records[i];
      Require(p.species==1 && ids[i]!=0,"invalid ion trajectory");
      if(evolving) {
        auto state=changed.find(ids[i]);
        if(state!=changed.end()) {
          Require(!p.arrival,"changed weight on injected marker");
          auto& carried=state->second;
          if(!carried.correction) continue;
          // Exactly the representation conversion in ParticleWeightTransport::Finish.
          // A marker may cross into an ineligible leaf. Its new weight
          // must still be carried through the protected part of its path.
          if(carried.base!=cell.base) {
            carried.correction=static_cast<Real>(carried.correction)*carried.base/cell.base;
            carried.base=cell.base;
          }
          p.w=carried.correction*cell.base;
          Require(carried.correction>=1.e-50 && std::isfinite(p.w) && p.w>0,"weight conversion");
        }
      }
      ++counts.ions; counts.weight+=p.w;
      if(p.arrival) ++counts.arrivals;
      if(selected) {
        p.key=candidates.size()+1;
        p.species=ion;
        candidates.push_back(p);
        lineage.push_back(ids[i]);
      }
    }
    if(!selected || candidates.size()<=std::size_t(target.mergeMax)) return;
    cell.records=candidates.data();
    cell.size=candidates.size();
    Step step{push,0,0,0};
    KeyedDraws draws(randomSeed,cell.cell,ion,step);
    auto edits=Plan(policy,target,cell,ion,step,draws);
    if(!edits.error.empty()) throw std::invalid_argument(edits.error);
    counts.attempts+=edits.before>std::size_t(target.mergeMax);
    counts.draws+=draws.count();
    for(const auto& refusal:edits.refusals) counts.refusals+=refusal.second;
    Corners increment{};
    std::vector<bool> consumed(cell.size);
    std::size_t removed=0;
    for(const auto& edit:edits.edits) {
      Require(edit.stage==Stage::Merge && edit.inputs.size()>edit.outputs.size(),"nonmerge tape edit");
      ++counts.groups;
      Work before;
      for(auto key:edit.inputs) {
        Require(key>0 && key<=cell.size && !consumed[key-1],"reused or stale merge input");
        consumed[key-1]=true;
        before.push_back(candidates[key-1]);
      }
      Require(CheckTuple(before,edit.outputs,cell.base).empty(),"unbalanced merge tuple");
      for(std::size_t j=0;j<before.size();++j) {
        const auto& old=before[j];
        Require(!old.arrival,"arrival edited");
        const auto id=lineage[old.key-1];
        double correction=0;
        if(j<edit.outputs.size()) correction=OrbitCorrection(old,edit.outputs[j],cell.base);
        else ++removed;
        if(evolving) changed[id]={correction,cell.base};
        // The OFF drop cancels every unchanged marker analytically. For
        // survivors with the same trajectory use (w_new-w_old) * S(x),
        // evaluated on the value obtained AFTER the owner storage roundtrip.
        // This avoids summing a large unchanged charge twice. There is
        // no artificial boundary impulse at this zero-time operation.
        const double weight=correction*cell.base;
        counts.weight+=static_cast<Real>(weight)-old.w;
        if(weight!=old.w) leaf.Deposit(increment,old.x,(Bound(weight)-Bound(old.w))*chargeUnit);
      }
    }
    Require(edits.afterMerge+removed==edits.before,"merge census mismatch");
    counts.removed+=removed;
    counts.ions-=removed;
    leaf.Scatter(delta,1,increment);
  }
};
} // namespace PIC::ParticlePopulation::Charge
