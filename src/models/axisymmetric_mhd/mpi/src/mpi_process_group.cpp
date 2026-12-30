// mpi/src/mpi_process_group.cpp -- see amps_mhd/mpi_process_group.hpp.
#include "amps_mhd/mpi_process_group.hpp"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <utility>
#include <vector>

namespace AMPS::MHD {
namespace {

bool MpiIsRunning() {
  int started = 0, stopped = 0;
  MPI_Initialized(&started);
  if (started) MPI_Finalized(&stopped);
  return started && !stopped;
}

class MpiProcessGroup final : public ProcessGroup {
 public:
  // Takes over `own`, a duplicate made for this object.
  MpiProcessGroup(MPI_Comm own, std::size_t part_bytes) : comm_(own), part_(part_bytes) {
    MPI_Comm_set_errhandler(comm_, MPI_ERRORS_ARE_FATAL);
    MPI_Comm_size(comm_, &size_);
    MPI_Comm_rank(comm_, &rank_);
  }
  ~MpiProcessGroup() override {
    if (MpiIsRunning()) MPI_Comm_free(&comm_);
  }
  MpiProcessGroup(const MpiProcessGroup&) = delete;
  MpiProcessGroup& operator=(const MpiProcessGroup&) = delete;

  int size() const override { return size_; }
  int rank() const override { return rank_; }

  // Every receive is posted before the first send.  The parts of one message
  // carry one tag; MPI delivers messages of one sender, tag and communicator
  // in the order in which they were sent, and matches receives in the order in
  // which they were posted.
  void Swap(const std::vector<ProcessMessage>& messages) override {
    requests_.clear();
    for (const ProcessMessage& m : messages)
      for (std::size_t at = 0; at < m.in_bytes; at += part_) {
        requests_.emplace_back();
        MPI_Irecv(static_cast<unsigned char*>(m.in) + at, Part(m.in_bytes, at), MPI_BYTE, m.partner, m.label, comm_, &requests_.back());
      }
    for (const ProcessMessage& m : messages)
      for (std::size_t at = 0; at < m.out_bytes; at += part_) {
        requests_.emplace_back();
        MPI_Isend(static_cast<const unsigned char*>(m.out) + at, Part(m.out_bytes, at), MPI_BYTE, m.partner, m.label, comm_,
                  &requests_.back());
      }
    if (!requests_.empty()) MPI_Waitall(static_cast<int>(requests_.size()), requests_.data(), MPI_STATUSES_IGNORE);
  }

  void Least(double* values, int count) override { MPI_Allreduce(MPI_IN_PLACE, values, count, MPI_DOUBLE, MPI_MIN, comm_); }
  void Least(std::int64_t* values, int count) override { MPI_Allreduce(MPI_IN_PLACE, values, count, MPI_INT64_T, MPI_MIN, comm_); }

  void Broadcast(int from, void* data, std::size_t bytes) override {
    for (std::size_t at = 0; at < bytes; at += part_)
      MPI_Bcast(static_cast<unsigned char*>(data) + at, Part(bytes, at), MPI_BYTE, from, comm_);
  }

  // In rounds: MPI places a block by an `int` offset, so a round carries as
  // much of every block as keeps the sum of all within one part.  Processes
  // beyond the last block give nothing.
  void ShareWithAll(void* blocks, std::size_t block_bytes, int count) override {
    const std::size_t n = static_cast<std::size_t>(count);
    if (n == 0) return;
    const std::size_t step = std::max<std::size_t>(1, part_ / n);
    std::vector<int> lengths(static_cast<std::size_t>(size_), 0), offsets(static_cast<std::size_t>(size_), 0);
    unsigned char* const all = static_cast<unsigned char*>(blocks);
    for (std::size_t at = 0; at < block_bytes; at += step) {
      const std::size_t length = std::min(step, block_bytes - at);
      for (std::size_t k = 0; k < n; ++k) {
        lengths[k] = static_cast<int>(length);
        offsets[k] = static_cast<int>(k * length);
      }
      round_.resize(n * length);
      const bool gives = rank_ < count;
      const unsigned char* mine = gives ? all + static_cast<std::size_t>(rank_) * block_bytes + at : all;
      MPI_Allgatherv(mine, gives ? static_cast<int>(length) : 0, MPI_BYTE, round_.data(), lengths.data(), offsets.data(), MPI_BYTE, comm_);
      for (std::size_t k = 0; k < n; ++k) std::memcpy(all + k * block_bytes + at, round_.data() + k * length, length);
    }
  }

 private:
  // Length of the part of a message of `bytes` bytes that begins at `at`.
  int Part(std::size_t bytes, std::size_t at) const { return static_cast<int>(std::min(part_, bytes - at)); }

  MPI_Comm comm_;
  std::size_t part_;
  int size_ = 0, rank_ = 0;
  std::vector<MPI_Request> requests_;  // kept between calls for their storage
  std::vector<unsigned char> round_;
};

}  // namespace

Result<std::shared_ptr<ProcessGroup>> MakeMpiProcessGroup(MPI_Comm communicator, std::size_t part_bytes) {
  const char* op = "MakeMpiProcessGroup";
  if (!MpiIsRunning()) return MakeError(Code::invalid_input, op, "MPI is not running: the application starts and stops it");
  if (communicator == MPI_COMM_NULL) return MakeError(Code::invalid_input, op, "the null communicator was given");
  int between = 0;
  MPI_Comm_test_inter(communicator, &between);
  if (between) return MakeError(Code::invalid_input, op, "an intercommunicator was given; the processes of a group form one set");
  MPI_Comm own = MPI_COMM_NULL;
  if (MPI_Comm_dup(communicator, &own) != MPI_SUCCESS) return MakeError(Code::unsupported, op, "MPI could not duplicate the communicator");
  // The answer is the same on every process: a value that one of them does not
  // accept, or that two give differently, is refused by all.
  const bool good = part_bytes > 0 && part_bytes <= kMpiPartBytes;
  const std::int64_t mine = good ? static_cast<std::int64_t>(part_bytes) : 0;
  std::int64_t v[2] = {mine, -mine};  // the smallest, and the largest with the other sign
  MPI_Allreduce(MPI_IN_PLACE, v, 2, MPI_INT64_T, MPI_MIN, own);
  if (v[0] == 0 || v[0] != -v[1]) {
    MPI_Comm_free(&own);
    return MakeError(Code::invalid_input, op, "part_bytes must lie in 1 .. 2^30 and be the same on every process");
  }
  return std::shared_ptr<ProcessGroup>(new MpiProcessGroup(own, part_bytes));
}

std::string MpiLibraryVersion() {
  char text[MPI_MAX_LIBRARY_VERSION_STRING] = "";
  int length = 0;
  MPI_Get_library_version(text, &length);
  // One line: the text may hold line feeds and end in one.
  std::string line;
  for (int k = 0; k < length && text[k] != '\0'; ++k) line += (text[k] == '\n' || text[k] == '\r' || text[k] == '\t') ? ' ' : text[k];
  while (!line.empty() && line.back() == ' ') line.pop_back();
  return line;
}

std::string MpiProcessorName() {
  char text[MPI_MAX_PROCESSOR_NAME] = "";
  int length = 0;
  MPI_Get_processor_name(text, &length);
  return std::string(text, static_cast<std::size_t>(length));
}

}  // namespace AMPS::MHD
