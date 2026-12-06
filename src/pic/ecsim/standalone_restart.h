#pragma once

#include <cstdint>
#include <string>

// Restart convention for standalone, fixed-step, full-orbit ECSIM. Call
// BeginResume before Init_IC to establish dt and c*dt without loading cold
// initial fields. Restore consumes a COMPLETE step, after particle exchange
// and the Jhat/M deposit. It returns the cycle whose fields and particles
// were recovered. E is at n and n-1+theta, B at n and n-1, marker positions
// at n+1/2 and velocities at n. Neither a half-updated checkpoint nor a lone
// particle file satisfies this contract. Fresh starts use the ordinary API.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::StandaloneRestart {
enum class Phase { Fresh, AwaitingFiles, NeedsRebuild, Running };
inline Phase phase=Phase::Fresh;
inline unsigned deposits=0, builds=0;

// The driver identity describes boundary and source schedules, additional
// field/marker layouts and any material law. These are application inputs,
// outside the generic checkpoint writer. Rank-local pointers and caches
// are reconstructed; the selector is stored as a logical slot number.
void BeginResume();
void Save(const std::string& directory,std::uint64_t driverIdentity);
long Restore(const std::string& directory,std::uint64_t driverIdentity);
void PublishRestoredFields();
// Optional first-use observer for the small equivalence test. Called only
// during the single restart-triggered rebuild, before the RHS is assembled.
inline void (*observeReconstructedDeposit)()=nullptr;

inline bool ValidMagneticSlots(int previous,int current) {
  constexpr int vectorBytes=3*sizeof(double);
  return (current==0 && previous==vectorBytes) || (current==vectorBytes && previous==0);
}
}
