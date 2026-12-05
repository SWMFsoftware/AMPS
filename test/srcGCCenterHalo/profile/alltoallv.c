/* Optional PMPI witness for the single-threaded ECSIM halo tests. Build as
 * a shared library with mpicc -O2 -shared -fPIC; preload only the AMPS
 * executable in its fresh case directory. The normal solver is unmodified.
 * For each peer record the actual MPI send/receive counts in BYTES including
 * self. Summing sends with peer != rank measures inter-rank payload exactly
 * once. This counts the selected fields and MPI calls, not protocol overhead,
 * interconnect packets or the entire cell record. Elapsed seconds measure
 * time inside the collective, including local MPI processing and wait.
 */
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>

int MPI_Alltoallv(const void *send, const int *sendcounts, const int *senddisp,
                  MPI_Datatype sendtype, void *recv, const int *recvcounts,
                  const int *recvdisp, MPI_Datatype recvtype, MPI_Comm comm) {
  const double start = PMPI_Wtime();
  const int rc = PMPI_Alltoallv(send, sendcounts, senddisp, sendtype,
                                recv, recvcounts, recvdisp, recvtype, comm);
  const double elapsed = PMPI_Wtime() - start;
  if (rc != MPI_SUCCESS) return rc;
  static FILE *file;
  static unsigned long sequence;
  int peers, rank, inter;
  PMPI_Comm_test_inter(comm, &inter);
  if (inter) PMPI_Comm_remote_size(comm, &peers);
  else PMPI_Comm_size(comm, &peers);
  PMPI_Comm_rank(comm, &rank);
  if (!file) {
    int world_rank;
    char path[80];
    PMPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
    snprintf(path, sizeof(path), "alltoallv-rank-%d.tsv", world_rank);
    file = fopen(path, "wx");
    if (!file) { perror(path); PMPI_Abort(comm, EXIT_FAILURE); }
    fprintf(file, "# sequence comm_rank peer_count inter elapsed_s then (send_bytes recv_bytes) per peer\n");
  }
  /* In-place exchange ignores the send arguments; its input has the receive
   * layout. Counts times MPI_Type_size give payload, irrespective of stride. */
  int send_size, recv_size;
  PMPI_Type_size(recvtype, &recv_size);
  if (send == MPI_IN_PLACE) { send_size = recv_size; sendcounts = recvcounts; }
  else PMPI_Type_size(sendtype, &send_size);
  fprintf(file, "%lu %d %d %d %.9g", sequence++, rank, peers, inter, elapsed);
  for (int p = 0; p < peers; ++p)
    fprintf(file, " %lld %lld", (long long)sendcounts[p]*send_size, (long long)recvcounts[p]*recv_size);
  fputc('\n', file);
  return rc;
}
