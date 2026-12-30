// amps_mhd/mpi_process_group.hpp -- a ProcessGroup (amps_mhd/process_group.hpp)
// on an MPI communicator.  Library `amhd_mpi`, built with AMHD_MPI=1 only.
//
// STATUS: EXPERIMENTAL (PARALLELIZATION_PROPOSAL_v1.md, step MP3; DECISIONS.md
// item 79).
//
// Use
//   MPI is started and stopped by the application, never by this library.
//
//     MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
//     {
//       auto made = AMPS::MHD::MakeMpiProcessGroup(communicator);
//       if (!made.ok()) ...
//       std::shared_ptr<AMPS::MHD::ProcessGroup> group = made.value();
//       auto solver = AMPS::MHD::MeridianSolver::Create(mesh, problem, options, start_s, layout, group);
//       ...
//     }                       // the group and its solvers end before MPI does
//     MPI_Finalize();
//
// The communicator
//   is given by the application: all its processes, or a part of them.  The
//   group works on a duplicate, so that its messages cannot meet those of the
//   application.  MPI_COMM_WORLD is used only when it is what was given.
//   Making a group is collective over the communicator, and so is its end:
//   the last owner releases it on every process at the same point of the
//   program.  A group that is still alive when MPI has been stopped leaves the
//   duplicate to MPI.
//
// Threads
//   One thread, the one that started MPI, calls the group:
//   MPI_THREAD_FUNNELED is enough.
//
// Failure behaviour
//   MakeMpiProcessGroup refuses with Code::invalid_input when MPI is not
//   running, for the null communicator and for an intercommunicator.  Later
//   failures of MPI end the program (MPI_ERRORS_ARE_FATAL on the duplicate,
//   whatever the application has set on its own communicator).
//
// Long messages
//   MPI counts bytes with `int`.  A message longer than `part_bytes` is sent
//   in parts; the default is 1 GiB, which is also the most that is accepted.
//   The argument exists so that the parts can be tested with short messages.
//   Every process must give the same value: another value on one of them is
//   refused on all (Code::invalid_input).
#pragma once

#include <mpi.h>

#include <cstddef>
#include <memory>
#include <string>

#include "amps_mhd/process_group.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

inline constexpr std::size_t kMpiPartBytes = std::size_t{1} << 30;

Result<std::shared_ptr<ProcessGroup>> MakeMpiProcessGroup(MPI_Comm communicator, std::size_t part_bytes = kMpiPartBytes);

// For the record of a run: the version text of the MPI library in one line
// (MPI_Get_library_version), and the name of the machine this process runs on
// (MPI_Get_processor_name).
std::string MpiLibraryVersion();
std::string MpiProcessorName();

}  // namespace AMPS::MHD
