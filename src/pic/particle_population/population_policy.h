#pragma once
#include "population_types.h"
#include "population_draws.h"
#include <cmath>
#include <algorithm>
#include <limits>

namespace PIC::ParticlePopulation {
namespace PolicyDetail {
// N0 fits a signed int. The largest possible cube root is 1290.
// Integer search avoids treating a rounded cbrt as an exact lattice.
inline int lattice(int n) {
  for(int k=1; k<=1290; ++k) {
    const int cube=k*k*k;
    if(cube>=n) return cube==n?k:0;
  }
  return 0;
}
inline bool target(const Policy& p,int level,bool collar,Target& t) {
  t={};
  double scale=1,base=p.baseParticlesPerCell;
  if(p.targetPolicy==TargetPolicy::Level) scale=level?p.levelRatio:1.;
  else if(p.targetPolicy==TargetPolicy::ConstantVolume) {
    const int k=std::max(p.minPerAxis,lattice(p.baseParticlesPerCell)/(1<<level));
    base=double(k)*k*k;
  } else if(!level && collar) {
    // One coarse cell occupies eight fine volumes. Raise only coarse
    // leaves adjacent to the refined patch, never their covered parents.
    t.raised=true;
    base*=8;
  }
  t.nominal=base*scale;
  // The original threshold multiplies by the limit BEFORE the level
  // ratio. Reassociating this product can change a decision by a marker.
  const double split=std::floor((base*p.splitLimit)*scale);
  const double merge=std::floor((base*p.mergeLimit)*scale);
  const auto max=std::numeric_limits<int>::max();
  if(!(t.nominal>0 && t.nominal<=max && split>=0 && split<=max && merge>=0 && merge<max)) return false;
  t.splitMax=int(split);
  t.mergeMax=int(merge);
  t.splitGoal=p.targetPolicy==TargetPolicy::Level?std::max(p.baseParticlesPerCell,t.splitMax):int(base);
  return true;
}
}

// The same typed checks protect file input and direct API callers. Reject
// inactive non-default members as well. An input file additionally rejects
// an explicitly supplied inactive key even if it spells the default.
inline std::string ValidatePolicy(const Policy& p) {
  if(unsigned(p.backend)>1 || unsigned(p.action)>2 || unsigned(p.species)>2 ||
     unsigned(p.scope)>3 || unsigned(p.locality)>1 || unsigned(p.targetPolicy)>2 ||
     unsigned(p.splitMethod)>1 || unsigned(p.mergeMethod)>unsigned(MergeMethod::ChargeDiagonal)) return "invalid population enum";
  const bool port=p.backend==Backend::PhaseSpace, fast=p.mergeMethod==MergeMethod::Fast;
  if(p.baseParticlesPerCell<1) return "adaptive requires positive base_particles_per_cell";
  if(port || p.targetPolicy==TargetPolicy::ConstantVolume) {
    const int k=PolicyDetail::lattice(p.baseParticlesPerCell);
    if(!k) return "base_particles_per_cell must be a perfect cube";
    if(p.minPerAxis<1 || p.minPerAxis>k) return "min_per_axis outside [1,k]";
  }
  if((p.targetPolicy!=TargetPolicy::ConstantVolume && p.minPerAxis!=1) ||
     (p.targetPolicy!=TargetPolicy::Interface && p.collarCells!=2) ||
     (p.targetPolicy!=TargetPolicy::Level && p.levelRatio!=1.2)) return "unused target parameter";
  if(p.collarCells<1 || p.collarCells>2 || !std::isfinite(p.levelRatio) || p.levelRatio<=0 ||
     !(p.splitLimit>0 && p.splitLimit<=1) || !std::isfinite(p.mergeLimit) || p.mergeLimit<1 ||
     !std::isfinite(p.maxWeightRatio) || p.maxWeightRatio<1 ||
     !std::isfinite(p.splitDensityFloorCm3) || p.splitDensityFloorCm3<0) return "invalid population limit";
  if((!p.splitting() && (p.splitLimit!=.8 || p.splitDensityFloorCm3!=0)) ||
     (!p.merging() && p.mergeLimit!=1.5) ||
     ((port || !p.merging()) && p.locality!=Locality::Local) ||
     ((!port || !p.splitting()) && (p.splitMethod!=SplitMethod::Spatial || p.maxWeightRatio!=1)))
    return "unused population action parameter";
  if((port && p.merging())!=(p.mergeMethod!=MergeMethod::Unset))
    return "merge_method required only for phase-space merging";
  if(ChargeConstrained(p.mergeMethod)) {
    // The 12- and 14-row kernels have fixed-size null-space bases.
    // Mixing it with a split in the same transaction would also invalidate
    // the frozen-trajectory replay, which requires unchanged positions.
    if(p.mergeOld!=16 || p.mergeNew!=15 || p.mergeTries<1 || p.mergeLight ||
       p.action!=Action::MergeOnly || !std::isfinite(p.mergeRatioMax) || p.mergeRatioMax<1 ||
       !std::isfinite(p.mergeRatioMax*16/15)) return "charge requires merge-only, 16 to 15 and valid attempts and ratio";
  } else if(fast) {
    if(p.mergeNew<5 || p.mergeNew>16 || p.mergeOld<=p.mergeNew || p.mergeTries<1 ||
       !std::isfinite(p.mergeRatioMax) || p.mergeRatioMax<1 ||
       !std::isfinite(p.mergeRatioMax*p.mergeOld/p.mergeNew)) return "invalid fast merge parameters";
  } else if(p.mergeOld || p.mergeNew || p.mergeTries || p.mergeRatioMax!=0 || p.mergeLight)
    return "group parameters require fast or charge merging";
  if(!std::isfinite(p.lightRatioMax) || p.lightRatioMax<1 || (!p.mergeLight && p.lightRatioMax!=10))
    return "invalid or unused light_ratio_max";
  Target t;
  for(int l=0;l<2;++l) for(bool collar:{false,true})
    if(!PolicyDetail::target(p,l,collar,t)) return "population count overflow";
  return {};
}
namespace Wind {
// No general adaptive runtime is implied by this experiment. Freeze the
// exact Phase 4 charge-diagonal policy apart from the two approved masks.
// The normal parser also validates inactive keys and numerical ranges.
inline bool SupportedPolicy(const Policy& p) {
  return ValidatePolicy(p).empty() && p.backend==Backend::PhaseSpace &&
      p.action==Action::MergeOnly && p.species==Species::Ions &&
      (p.scope==Scope::DownstreamCoarse || p.scope==Scope::DownstreamLateralCoarse) &&
      p.targetPolicy==TargetPolicy::Level && p.baseParticlesPerCell==27 &&
      p.mergeLimit==1.5 && p.levelRatio==1.2 && p.mergeMethod==MergeMethod::ChargeDiagonal &&
      p.mergeOld==16 && p.mergeNew==15 && p.mergeTries==3 && p.mergeRatioMax==4;
}
}

inline Target BuildTarget(const Policy& p,int level,bool collar) {
  const auto error=ValidatePolicy(p);
  if(!error.empty()) throw std::invalid_argument(error);
  Target target;
  if(level<0 || level>1 || !PolicyDetail::target(p,level,collar,target))
    throw std::invalid_argument("population requires a fixed zero- or one-level mesh");
  return target;
}
CellPlan Plan(const Policy&,const Target&,CellView,int species,Step,DrawSource&,bool referenceOrder=false);
}
