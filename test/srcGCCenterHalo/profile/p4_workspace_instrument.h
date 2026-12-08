#ifndef AMPS_TEST_P4_WORKSPACE_INSTRUMENT_H
#define AMPS_TEST_P4_WORKSPACE_INSTRUMENT_H

#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <memory>
#include <type_traits>
#include <vector>

// Private full-orbit timing builds include this header through the P4
// overlay. Production builds do not see it. Only the two packing vectors
// use the allocator below. Matrix, MPI library, and particle allocations
// are deliberately outside these counters. Runs use one application thread
// per rank and blocking communication.
namespace P4WorkspaceProfile {
struct Sample {
  unsigned long long allocations=0, frees=0, allocated=0, released=0;
  unsigned long long liveBefore=0, liveAfter=0, peak=0, offRankBytes=0;
  unsigned int exchanges=0, rebuilds=0;
  std::uint64_t schedule=14695981039346656037ull;
  double total=0, heap=0, pack=0, mpi=0, unpack=0;
};

inline bool Enabled() {
  static const bool enabled=std::getenv("AMPS_P4_PACK_PROFILE")!=nullptr;
  return enabled;
}

inline std::array<Sample,128> history{};
inline std::size_t count=0;
inline unsigned long long live=0;
inline int rank=-1;
inline Sample* active=nullptr;

inline void Write() {
  char path[64];
  std::snprintf(path,sizeof(path),"p4-pack-profile-rank-%d.tsv",rank);
  auto* file=std::fopen(path,"wx");
  if (!file) std::abort();
  std::fprintf(file,"# prepare rebuilds allocations frees allocated released live_before live_after peak exchange_calls inter_rank_bytes layout_hash prepare_s heap_s pack_s mpi_s unpack_s\n");
  for (std::size_t i=0;i<count;++i) {
    const auto& s=history[i];
    std::fprintf(file,"%zu %u %llu %llu %llu %llu %llu %llu %llu %u %llu %llu %.17g %.17g %.17g %.17g %.17g\n",
                 i+1,s.rebuilds,s.allocations,s.frees,s.allocated,s.released,
                 s.liveBefore,s.liveAfter,s.peak,s.exchanges,s.offRankBytes,
                 static_cast<unsigned long long>(s.schedule),s.total,s.heap,s.pack,s.mpi,s.unpack);
  }
  if (std::fclose(file)) std::abort();
}

class Prepare {
  double start_=0.;
 public:
  explicit Prepare(int process) {
    if (!Enabled()) return;
    if (active || count==history.size()) std::abort();
    if (rank<0) {
      rank=process;
      // Keep I/O out of timed phases. The exit handler writes only
      // already-collected data and does not call MPI after finalization.
      if (std::atexit(Write)) std::abort();
    }
    active=&history[count++];
    active->liveBefore=active->peak=live;
    start_=MPI_Wtime();
  }
  ~Prepare() {
    if (!Enabled()) return;
    active->total=MPI_Wtime()-start_;
    active->liveAfter=live;
    active=nullptr;
  }
};

inline void NewPlan() {
  if (active) ++active->rebuilds;
}

template<class Function>
void Measure(double Sample::*slot,Function run) {
  if (!active) {
    run();
    return;
  }
  const double start=MPI_Wtime();
  run();
  active->*slot+=MPI_Wtime()-start;
}

template<class T>
class Allocator {
 public:
  using value_type=T;
  using is_always_equal=std::true_type;
  Allocator() noexcept=default;
  template<class S> Allocator(const Allocator<S>&) noexcept {}

  T* allocate(std::size_t n) {
    T* pointer=nullptr;
    Measure(&Sample::heap,[&]{pointer=std::allocator<T>{}.allocate(n);});
    if (Enabled()) {
      live+=n*sizeof(T);
      if (active) {
        ++active->allocations;
        active->allocated+=n*sizeof(T);
        if (live>active->peak) active->peak=live;
      }
    }
    return pointer;
  }

  void deallocate(T* pointer,std::size_t n) noexcept {
    Measure(&Sample::heap,[&]{std::allocator<T>{}.deallocate(pointer,n);});
    if (Enabled()) {
      if (live<n*sizeof(T)) std::abort();
      live-=n*sizeof(T);
      if (active) {
        ++active->frees;
        active->released+=n*sizeof(T);
      }
    }
  }

  template<class S> bool operator==(const Allocator<S>&) const noexcept {return true;}
  template<class S> bool operator!=(const Allocator<S>&) const noexcept {return false;}
};

inline void Wire(const std::vector<int>& send,const std::vector<int>& recv,std::size_t width) {
  if (!active) return;
  ++active->exchanges;
  // Counts include each selected component. Count sends to other ranks
  // once and keep a fingerprint of both count vectors in MPI peer order.
  // The fingerprint is a diagnostic for changed schedules, not a proof
  // of wire equivalence. The independent PMPI test compares exact counts.
  auto add=[](std::uint64_t bits) {
    active->schedule=(active->schedule^bits)*1099511628211ull;
  };
  add(width);
  for (std::size_t peer=0;peer<send.size();++peer) {
    add(send[peer]);
    add(recv[peer]);
    if (peer!=static_cast<std::size_t>(rank)) active->offRankBytes+=send[peer]*width;
  }
}
}
#endif
