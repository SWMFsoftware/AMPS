#pragma once

#include <array>
#include <chrono>
#include <cstddef>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace AMPS::Input {
struct Block;
struct Status;
}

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
  bool gatherSamples=false;
  bool threadedAssembly=false;
  int fieldThreads=1;
  bool sortedParticles=false;
  // field_partition = distributed: each rank evaluates a contiguous share of
  // the packed curl rows, the curl-transpose outputs and the nodal magnetic
  // projection, and MPI_Allgatherv rebuilds the replicated vectors. Every
  // output keeps its terms, order and expression (bounded_field_storage.h).
  bool distributedField=false;
  // field_sums = ordered (requires distributedField): the source, response
  // and comoving-moment sums are reduced in a fixed order by the owners of
  // contiguous master ranges (BoundedFieldStorage::OrderedSum) instead of
  // MPI_Allreduce. Reproducible, but not bitwise equal to the Allreduce.
  // Also true for field_sums = owner, which keeps these vector sums.
  bool orderedSums=false;
  // field_sums = owner (stage 3; requires distributedField, implies
  // orderedSums): the scalar sums of the advance (the RHS scale, the
  // residual norm, the field and residual work, the field-energy change and
  // the six radiation face works) become owner-blocked sums. Each rank adds
  // its owned entries in ascending index in long double, with the code's
  // own term expression; one MPI_Allgather of the partials follows, and
  // every rank adds them in rank order (bounded_owned_layout.h). A fixed,
  // reproducible order that differs from the sequential sum by rounding.
  bool ownerSums=false;
  // field_partition = owned (stage 3; requires field_sums = owner and sets
  // distributedField as well): each rank computes the field work of the
  // entries it owns and exchanges halos point to point
  // (bounded_owned_layout.h). Bitwise equal to field_partition =
  // distributed with field_sums = owner on the same rank count. Step 3.2
  // (development): only the comoving drift takes the owned path; the rest of
  // the step keeps the distributed path.
  bool ownedField=false;
};

// Parse the optional runtime block on rank zero. The application owns the
// document and any boundary callbacks. After checking the parse result,
// broadcast the selection and configure it collectively after InitMPI and
// before initializing the bounded advance or importing particle lists.
AMPS::Input::Status ParseBlock(const AMPS::Input::Block& block,Settings& selection);
void BroadcastSettings(Settings& selection);
void Configure(const Settings& selection);

// Configure installs this policy once on the initiating MPI thread.
// Workers only read it. A separate push flag limits the weight
// and hit paths to the fixed-mesh, unsplit, full-orbit sweep.
inline Settings settings;
inline bool pushing=false;
inline int actualMoverWorkers=0;
inline void (*verifyMove)()=nullptr;
inline void (*afterMove)()=nullptr;
inline std::size_t (*launchOrdinal)(long)=nullptr;
inline bool Hybrid() { return settings.mode==Mode::Hybrid; }
inline bool Cells() { return pushing && settings.cellMover; }

// Complete every worker range before returning to the initiating thread.
// The callback owns disjoint destinations and makes no MPI calls. Static
// ranges preserve locality and keep indexed scratch exclusive to a worker.
template<class Work>
void For(std::size_t size,int threads,const Work& work) {
#ifdef _OPENMP
  if(threads>1) {
    #pragma omp parallel num_threads(threads)
    {
      const int worker=omp_get_thread_num();
      #pragma omp for schedule(static)
      for(std::size_t index=0;index<size;++index) work(index,worker);
    }
    return;
  }
#else
  (void)threads;
#endif
  for(std::size_t index=0;index<size;++index) work(index,0);
}

// Compress a scatter route by destination without changing the order of
// contributions to any one destination. Enumeration is repeated during
// setup to avoid building a second full list before packing.
template<class Entry>
struct OrderedIncidence {
  std::vector<std::size_t> offsets;
  std::vector<Entry> entries;

  template<class Enumerate>
  void Build(std::size_t destinations,const Enumerate& enumerate) {
    offsets.assign(destinations+1,0);
    enumerate([&](std::size_t key,const Entry&) {++offsets[key+1];});
    for(std::size_t i=0;i<destinations;++i) offsets[i+1]+=offsets[i];
    entries.resize(offsets.back());
    auto next=offsets;
    enumerate([&](std::size_t key,const Entry& entry) {entries[next[key]++]=entry;});
  }

  std::size_t Bytes() const {
    return offsets.capacity()*sizeof(std::size_t)+entries.capacity()*sizeof(Entry);
  }
};

enum class Phase : std::size_t {
  Prepare, Drift, Advance, Krylov, Apply, Dot, ResponseSum, Publish, Move,
  ChargeComplete, Setup, StorageSetup, Moment, DriftFinish, MagneticProjection,
  ParticleDeposit, SourceSum, Assembly, NativeInitialAction, MidpointSum, Residual,
  Curl, CurlTranspose, Response, MoverFields, FieldGather,
  // Stage-2 attribution. drift_sum and drift_smooth split drift_finish
  // (moment Allreduce; ratio, smoothing and motional field). rhs, the
  // residual norm and field_update time the full-vector work of advance
  // around the solve. field_gather also counts the drift-chart gathers.
  DriftSum, DriftSmooth, RightHandSide, ResidualNorm, FieldUpdate,
  // Stage-3 attribution. drift_begin is the full-length moment clear inside
  // drift; source_clear the full-length source clear inside prepare (both
  // were unlabelled in stage 2). scalar_sum times the owner-sum Allgathers
  // (field_sums = owner); owned_setup the owned layout and its self-tests;
  // owned_shadow the witness-mode route and fold checks. owned_exchange
  // (field_partition = owned) the point-to-point halos P1, P3 and P5 and
  // the drift validity flag; in that path the compute phases contain no
  // communication, and the folds (P2) are timed by drift_sum, source_sum
  // and response_sum.
  DriftBegin, SourceClear, ScalarSum, OwnedSetup, OwnedShadow, OwnedExchange, Count
};
inline constexpr std::array<const char*,static_cast<std::size_t>(Phase::Count)> phaseNames{
    "prepare","drift","advance","krylov","action","dot","response_sum","publish",
    "move","charge_complete","setup","storage_setup","moment","drift_finish","magnetic_projection",
    "particle_deposit","source_sum","assembly","native_initial_action","midpoint_sum","physical_residual",
    "curl","curl_transpose","response","mover_fields","field_gather",
    "drift_sum","drift_smooth","rhs","residual_norm","field_update",
    "drift_begin","source_clear","scalar_sum","owned_setup","owned_shadow","owned_exchange"};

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
