#pragma once
#include "population_owner.h"

namespace PIC::ParticlePopulation {

// One instance per fixed mesh and ownership generation. Run is collective,
// including on ranks with no records. A shadow obtains a projected receipt
// without consuming the step. IsolatedCommit is for live-list development
// tests only. Neither mode is installed as an adaptive Task 8 policy.
class OwnerController {
  bool initialized=false;
  Step previous{};
  unsigned long localMeshRevision=0;
  std::uint64_t configuration=0;
public:
  OwnerController()=default;
  OwnerController(const OwnerController&)=delete;
  OwnerController& operator=(const OwnerController&)=delete;
  OwnerReport Run(const OwnerRequest&,OwnerPlanner&) noexcept;
};
}
