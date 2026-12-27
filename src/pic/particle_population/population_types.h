#pragma once

#include <array>
#include <cstdint>
#include <cstddef>
#include <string>
#include <vector>
#include <map>
#include <utility>

namespace PIC::ParticlePopulation {
using Vec=std::array<double,3>;
using RecordKey=std::uint64_t;
struct CellKey { std::uint32_t level=0,i=0,j=0,k=0; };
struct Step { std::uint64_t push=0,meshEpoch=0,ownerEpoch=0,populationEpoch=0; };

// Physical positions and velocities are in the solver's Cartesian units.
// w is the positive represented population W_block * correction, never
// charge or a signed coefficient. Keys are unique within a plan, including
// intermediate replacements. An owner slot is not a random-stream key.
struct Record {
  RecordKey key=0;
  Vec x{},v{};
  double w=0;
  int species=0;
  bool arrival=false;
};
struct CellView {
  CellKey cell{};
  Vec low{},high{};
  double base=1,volumeM3=1;
  const Record* records=nullptr;
  std::size_t size=0;
  double numberUnit=1; // physical particles per solver weight
  double referenceVelocityPerUnit=1; // velocity in comparator units per solver velocity unit
};

enum class Backend { Amps, PhaseSpace };
enum class Action { MergeOnly, SplitOnly, Both };
enum class Species { Ions, Electrons, Both };
enum class Scope { DownstreamCoarse, DownstreamLateralCoarse, Coarse, All };
enum class Locality { Local, Legacy };
enum class TargetPolicy { Level, ConstantVolume, Interface };
enum class SplitMethod { Spatial, Velocity };
// These ordinals travel on the existing population wire. Charge is an
// independent experimental selector. Preserve the first three wire values.
enum class MergeMethod { Unset, Accurate, Fast, Charge, ChargeDiagonal };
inline bool ChargeConstrained(MergeMethod method) {
  return method==MergeMethod::Charge || method==MergeMethod::ChargeDiagonal;
}
enum class Stage { Heavy, Split, Merge };
struct Policy {
  Backend backend=Backend::Amps;
  Action action=Action::MergeOnly;
  Species species=Species::Ions;
  Scope scope=Scope::DownstreamCoarse;
  Locality locality=Locality::Local;
  TargetPolicy targetPolicy=TargetPolicy::Level;
  SplitMethod splitMethod=SplitMethod::Spatial;
  MergeMethod mergeMethod=MergeMethod::Unset;
  int baseParticlesPerCell=0,collarCells=2,minPerAxis=1;
  double levelRatio=1.2,splitLimit=.8,mergeLimit=1.5,maxWeightRatio=1;
  int mergeOld=0,mergeNew=0,mergeTries=0;
  double mergeRatioMax=0,lightRatioMax=10,splitDensityFloorCm3=0;
  bool mergeLight=false;
  bool splitting() const { return action!=Action::MergeOnly; }
  bool merging() const { return action!=Action::SplitOnly; }
};

// Counts use binary64 threshold products in the declared evaluation order.
// splitMax is inclusive, mergeMax is the last count that does not merge.
struct Target {
  double nominal=0;
  int splitMax=0,mergeMax=0,splitGoal=0;
  bool raised=false;
};
struct Edit {
  Stage stage=Stage::Merge;
  std::vector<RecordKey> inputs;
  // First min(inputs,outputs) outputs reuse the corresponding input
  // slots. Extra outputs allocate, extra inputs release. Each output has
  // a NEW key, so further edits can refer to that exact version.
  std::vector<Record> outputs;
};
struct CellPlan {
  std::vector<Edit> edits;
  std::map<std::string,std::size_t> refusals;
  std::size_t before=0,afterHeavy=0,afterSplit=0,afterMerge=0;
  std::string error;
  CellPlan()=default;
  CellPlan(const CellPlan&)=delete;
  CellPlan& operator=(const CellPlan&)=delete;
  CellPlan(CellPlan&&)=default;
  CellPlan& operator=(CellPlan&&)=default;
};

// The controller provides an immutable view of one species. The two
// backends receive a disposable, ordered copy of eligible markers only.
// nextKey is strictly greater than all original keys, including arrivals.
struct KernelInput {
  const Policy& policy;
  const Target& target;
  const CellView& cell;
  bool allowSplit;
};
class DrawSource;
using Work=std::vector<Record>;
using Kernel=void(const KernelInput&,Work&,RecordKey&,DrawSource&,CellPlan&);
Kernel PlanAmps;
Kernel PlanPhaseSpace;
}
