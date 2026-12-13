#pragma once

#include <array>
#include <chrono>
#include <cstddef>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedOpenMP {

enum class Mode { Absent, Reference, Hybrid };
enum class Diagnostics { Summary, Trace, Witness };

struct Settings {
  Mode mode=Mode::Absent;
  bool threadedOperator=false;
  bool cellDeposit=false;
  bool cellMover=false;
  Diagnostics diagnostics=Diagnostics::Summary;
  bool fixedChunks=false;
  // Fixed topology only. Policies affect local storage and preserve term order.
  bool compactShape=false;
  bool packedCurl=false;
};

// The bounded advance installs this policy once on the initiating MPI
// thread. Workers only read it. A separate push flag limits the weight
// and hit paths to the fixed-mesh, unsplit, full-orbit sweep.
inline Settings settings;
inline bool pushing=false;
inline int actualMoverWorkers=0;
inline void (*verifyMove)()=nullptr;
inline void (*afterMove)()=nullptr;
inline std::size_t (*launchOrdinal)(long)=nullptr;
inline bool Hybrid() { return settings.mode==Mode::Hybrid; }
inline bool Cells() { return pushing && settings.cellMover; }

enum class Phase : std::size_t {
  Prepare, Drift, Advance, Krylov, Apply, Dot, ResponseSum, Publish, Move,
  ChargeComplete, Setup, StorageSetup, Moment, DriftFinish, MagneticProjection,
  ParticleDeposit, SourceSum, Assembly, NativeInitialAction, MidpointSum, Residual,
  Curl, CurlTranspose, Response, MoverFields, Count
};
inline constexpr std::array<const char*,static_cast<std::size_t>(Phase::Count)> phaseNames{
    "prepare","drift","advance","krylov","action","dot","response_sum","publish",
    "move","charge_complete","setup","storage_setup","moment","drift_finish","magnetic_projection",
    "particle_deposit","source_sum","assembly","native_initial_action","midpoint_sum","physical_residual",
    "curl","curl_transpose","response","mover_fields"};

struct PhaseTotal {
  double seconds=0.;
  unsigned long long calls=0;
};
inline std::array<PhaseTotal,phaseNames.size()> totals{};

// Timers start and stop on the initiating thread and include any worker
// joins and MPI waits inside their scope. Parent phases are inclusive.
// For example the drift time is already included in prepare, and action
// time within Krylov must be subtracted before estimating vector work.
class Timer {
  using Clock=std::chrono::steady_clock;
  const Phase phase;
  const bool enabled=settings.diagnostics!=Diagnostics::Summary;
  const Clock::time_point start=enabled ? Clock::now() : Clock::time_point{};
public:
  explicit Timer(Phase phase):phase(phase) {}
  ~Timer() {
    if(!enabled) return;
    auto& total=totals[static_cast<std::size_t>(phase)];
    total.seconds+=std::chrono::duration<double>(Clock::now()-start).count();
    ++total.calls;
  }
  Timer(const Timer&)=delete;
  Timer& operator=(const Timer&)=delete;
};
}
