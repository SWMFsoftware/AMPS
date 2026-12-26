#pragma once

#include "population_types.h"
#include <memory>

namespace PIC::ParticlePopulation {

// The AMPS allocator belongs to this rank. In particular GetTotalParticleNumber
// is an MPI sum and is never a valid subtrahend from the local buffer size.
// No MPI calls here. On hybrid builds this reports the pool available to the
// SERIAL list-inserting GetNewParticle(head,true), after the workers join.
bool LocalCapacity(long& used,long& maximum) noexcept;

enum class OwnerMode { Shadow, IsolatedCommit };
enum class OwnerError {
  None, Unsupported, UnfinishedPush, Stale, Disagreement, Allocation,
  Capacity, FreeList, Links, Geometry, Record, Arrival, Plan, Key, Moments,
  Count, Scratch, Exception
};

// Supplied by the producer of successful inlet insertions, absent for rim
// exits. The slot is meaningful only on its own rank at this push/epoch.
// event is an inlet key, independent of a slot newly recycled after impact.
struct Arrival {
  std::uint64_t push, populationEpoch, event;
  long slot;
};

struct OwnerRequest {
  Step step{};
  // AMPS increments its mesh counter during *local* block operations.
  // It can differ across ranks even for the same logical step.meshEpoch.
  unsigned long localMeshRevision=0;
  OwnerMode mode=OwnerMode::Shadow;
  bool exchangeComplete=false, claimsComplete=false;
  std::uint64_t configuration=0; // caller's common policy/geometry identity
  double lengthUnitM=1,numberUnit=1; // metres per solver length and count per w
  double referenceVelocityPerUnit=1; // comparator speed per solver speed
  std::vector<Arrival> arrivals;
  // Limit retained edit operands separately from the fixed physical buffer.
  // Exhaustion is a collective error, never an implicit partial sweep.
  std::size_t maxOperands=0;
};

struct OwnerCounts {
  std::uint64_t before=0, arrivals=0, added=0, removed=0, refused=0, cells=0;
};
// The two number ledgers refer to the same physical instant, before and
// after resampling. They include newly inserted markers in both inventories.
// Multiply weight by OwnerRequest::numberUnit to obtain physical number.
// Multiplication by the signed species charge belongs in the solver adapter.
struct SpeciesBudget {
  std::uint64_t before=0,after=0,arrivals=0;
  long double weightBefore=0,weightAfter=0,arrivalWeight=0;
};
struct OwnerReport {
  OwnerError error=OwnerError::None, localError=OwnerError::None;
  Step step{};
  OwnerCounts local{},global{}; // proposed for Shadow, actual for commit
  std::vector<SpeciesBudget> localSpecies,globalSpecies; // indexed by AMPS species id
  std::map<std::string,std::uint64_t> localRefusals;
  long localMaximum=0,localUsed=0;
  // globalMaximum is a diagnostic sum. Only the owner-local maximum
  // participates in admission. No rank may borrow another rank's slack.
  std::uint64_t transientSlots=0, globalPeakDemand=0,globalMaximum=0;
  bool committed=false;
};

// This callback is cell-local, read-only and noncollective. The view expires
// on return. One call per real cell and species, including empty cells. A
// caller with an exclusion returns a no-edit plan and the unchanged eligible
// count at each stage. Inlet records are visible for census and excluded by
// Plan. The owner independently refuses any attempted edit of an arrival.
struct OwnerPlanner {
  virtual ~OwnerPlanner()=default;
  virtual CellPlan operator()(CellView,int species)=0;
};

class OwnerController;
namespace Detail {
// Controller-only. Keep application of the plan separate from all fallible
// preparation. No mutable edit references escape into the adapter.
struct PreparedOwner {
  virtual ~PreparedOwner()=default;
private:
  friend class PIC::ParticlePopulation::OwnerController;
  virtual bool ApplyAndVerify() noexcept=0;
};
std::unique_ptr<PreparedOwner> PrepareOwner(const OwnerRequest&,OwnerPlanner&,OwnerReport&);
}
}
