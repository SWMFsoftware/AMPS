// amps_mhd/process_group.hpp -- the processes that share one calculation, as
// this library sees them.
//
// STATUS: EXPERIMENTAL (PARALLELIZATION_PROPOSAL_v1.md, step MP3; DECISIONS.md
// item 79).  Runs on several processes are development evidence; formal runs
// use one process and no group.
//
// Why an interface
// ----------------
// The core of the library contains no MPI.  A solver on several processes
// (MeridianSolver::Create with a group) and the programs that use one need a
// few operations between processes; this class names them.  The library
// `amhd_mpi` implements it on an MPI communicator
// (amps_mhd/mpi_process_group.hpp).  An application that has another way to
// pass messages can implement it itself.
//
// Rules
// -----
// * The processes are numbered 0 .. size()-1.  Process 0 is the ROOT: it
//   receives what is gathered, and it reads and writes files.
// * Every operation but Swap is COLLECTIVE: all processes call it, in the same
//   order.  Swap is called by the processes that a message concerns.
// * An operation returns when its result is in place and the caller's buffers
//   may be used again.
// * Data are bytes and are not converted: all processes must represent
//   numbers alike, and all must run the same executable on the same type of
//   processor.  Equal results on every number of processes depend on it.
// * A failure of the message system itself is not reported here; the
//   implementation ends the program.  There is no state to return to: the
//   other processes may be waiting.
// * One thread of a process calls the group.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

// One exchange with one other process: `out_bytes` bytes from `out` go there,
// `in_bytes` bytes from there arrive at `in`.  Either length may be zero;
// nothing is then sent or awaited.  The other process must name the same
// lengths, the other way round, under the same label.
struct ProcessMessage {
  int partner = 0;
  int label = 0;  // 0 .. 32767; tells apart the messages of one pair of processes
  const void* out = nullptr;
  std::size_t out_bytes = 0;
  void* in = nullptr;
  std::size_t in_bytes = 0;
};

class ProcessGroup {
 public:
  virtual ~ProcessGroup() = default;

  virtual int size() const = 0;
  virtual int rank() const = 0;
  bool root() const { return rank() == 0; }

  // All the messages at once; they do not wait for each other.
  virtual void Swap(const std::vector<ProcessMessage>& messages) = 0;

  // Replaces each of the `count` values by the smallest that a process gave.
  // No process may give a value that is not a number.  A minimum is exact:
  // the result does not depend on the number of processes or on their order.
  virtual void Least(double* values, int count) = 0;
  virtual void Least(std::int64_t* values, int count) = 0;

  // `bytes` bytes at `data` from the process `from` to all.
  virtual void Broadcast(int from, void* data, std::size_t bytes) = 0;

  // `blocks` holds `count` blocks of `block_bytes` bytes, count <= size().
  // Before the call, process n < count has filled block n; after it, every
  // process holds all of them.
  virtual void ShareWithAll(void* blocks, std::size_t block_bytes, int count) = 0;

  // 1, 2, ...: a number for something that all processes make together, in the
  // same order.  No message.  A solver takes one when it is created, so that
  // processes can compare which solvers they mean.
  std::uint64_t NextNumber() { return ++numbers_; }

 private:
  std::uint64_t numbers_ = 0;
};

// ---------------------------------------------------------------------------
// What the library builds from these operations.  Each accepts a null group,
// which stands for one process: nothing is sent, and the caller's own value is
// the answer.
// ---------------------------------------------------------------------------
inline bool IsRoot(const ProcessGroup* group) { return group == nullptr || group->root(); }

// The bytes of a text of any length from the process `from` to all.
inline void BroadcastText(ProcessGroup* group, int from, std::string* text) {
  if (group == nullptr) return;
  std::uint64_t length = text->size();
  group->Broadcast(from, &length, sizeof length);
  text->resize(static_cast<std::size_t>(length));
  if (length > 0) group->Broadcast(from, &(*text)[0], text->size());
}

// The outcome that the process `from` found, on every process, with all its
// fields.  What the others pass is ignored.
inline Status BroadcastStatus(ProcessGroup* group, int from, const Status& mine) {
  if (group == nullptr) return mine;
  const bool speaks = group->rank() == from;
  struct Fixed {
    std::int64_t ok, code, stage, index;
    std::uint64_t epoch;
  } f{1, 0, -1, -1, 0};
  Error e;
  if (speaks && !mine.ok()) {
    e = mine.error();
    f = {0, static_cast<std::int64_t>(e.code), e.stage, e.index, e.epoch};
  }
  group->Broadcast(from, &f, sizeof f);
  if (f.ok != 0) return Status::Ok();
  BroadcastText(group, from, &e.operation);
  BroadcastText(group, from, &e.detail);
  e.code = static_cast<Code>(f.code);
  e.stage = static_cast<int>(f.stage);
  e.index = f.index;
  e.epoch = f.epoch;
  return e;
}

// The outcome that the root found, on every process: for work that the root
// alone does, such as writing a file.
inline Status FromRoot(ProcessGroup* group, const Status& mine) { return BroadcastStatus(group, 0, mine); }

// The outcome of work that every process did for itself, on every process: Ok
// when all succeeded, otherwise the failure of the lowest process that failed.
inline Status FirstFailure(ProcessGroup* group, const Status& mine) {
  if (group == nullptr) return mine;
  std::int64_t failed = mine.ok() ? group->size() : group->rank();
  group->Least(&failed, 1);
  if (failed == group->size()) return Status::Ok();
  return BroadcastStatus(group, static_cast<int>(failed), mine);
}

// Whether every process gave the same 64 bits; the same answer everywhere.
inline bool SameOnAll(ProcessGroup* group, std::uint64_t bits) {
  if (group == nullptr) return true;
  // The complement turns the smallest value into the largest.
  const std::int64_t mine = static_cast<std::int64_t>(bits);
  std::int64_t v[2] = {mine, ~mine};
  group->Least(v, 2);
  return v[0] == ~v[1];
}

}  // namespace AMPS::MHD
