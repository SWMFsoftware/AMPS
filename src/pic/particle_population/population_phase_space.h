#pragma once
#include "population_types.h"

namespace PIC::ParticlePopulation {

// Optional selector evidence for an isolated replay. A replay DrawSource may
// also implement this interface. No test needs to bypass the actual planner.
enum class PhaseSpaceSelection {
  Candidates, VelocityOrder, VelocityPair, MergeBin, AccurateOrder,
  FastWeightOrder, MergeGroup
};
class PhaseSpaceTrace {
public:
  virtual ~PhaseSpaceTrace()=default;
  virtual void Selection(Stage stage,PhaseSpaceSelection selection,
                         std::uint64_t group,std::uint64_t attempt,
                         const std::vector<RecordKey>& keys)=0;
  // Bits 0..2 are clipped original positions, 3..5 are clipped children.
  virtual void SpatialClips(Stage,RecordKey,unsigned) {}
  virtual void VelocityBin(Stage,RecordKey,const std::array<int,3>&,unsigned) {}
  virtual void MergeGrid(int,double,const Vec&,const Vec&,const Vec&) {}
  virtual void MergeDecision(std::uint64_t,std::uint64_t,const std::string&) {}
};
}
