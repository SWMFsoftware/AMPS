// Test-only extension to the frozen GCV-11 adapter. Included in the private
// development build, inside its anonymous namespace. Uses the adapter's
// independent periodic geometry map and reads the production solver's rows.
void WritePhase3Matrix(int step) {
  if (!InList(P.dump_steps,step)) return;

  auto* solver=ECSIM::Solver;
  const auto report=GCV11::SolverAPI::ReadReport();
  const auto settings=GCV11::SolverAPI::Read();
  if (!report.valid || !settings.valid || ECSIM::corrCoeff!=0.0)
    Fatal(__LINE__,"the Phase-3 dump needs the solver API and corrCoeff=0");

  // Matrix rows have local indices 3*node + component. Remote matrix entries
  // name a compact halo slot rather than the sender's local node index.
  // MultiplyVector packs sender index SendExchangeBufferElementIndex[to][slot]
  // into that slot. Send the global IDs of those node blocks in exactly that
  // order. This cross-check uses the solver's actual routing and needs no
  // field exchange or extra production matvec.
  const int peers=PIC::nTotalThreads;
  std::vector<int> send_counts(peers),send_displs(peers),recv_counts(peers),recv_displs(peers);
  int send_size=0,recv_size=0;
  for (int peer=0;peer<peers;peer++) {
    send_displs[peer]=send_size,recv_displs[peer]=recv_size;
    send_size+=send_counts[peer]=solver->SendExchangeBufferLength[peer];
    recv_size+=recv_counts[peer]=solver->RecvExchangeBufferLength[peer];
  }
  std::vector<int> send(std::max(1,send_size)),recv(std::max(1,recv_size));
  for (int peer=0;peer<peers;peer++) for (int slot=0;slot<send_counts[peer];slot++) {
    const long int first_row=3L*solver->SendExchangeBufferElementIndex[peer][slot];
    if (first_row<0 || first_row+2>=(long int)S.R.size() || S.R[first_row]%3!=0
        || S.R[first_row+1]!=S.R[first_row]+1 || S.R[first_row+2]!=S.R[first_row]+2)
      Fatal(__LINE__,"Phase-3 dump cannot identify a sent corner block");
    send[send_displs[peer]+slot]=S.R[first_row];
  }
  MPI_Alltoallv(send.data(),send_counts.data(),send_displs.data(),MPI_INT,
      recv.data(),recv_counts.data(),recv_displs.data(),MPI_INT,MPI_GLOBAL_COMMUNICATOR);

  char filename[96];
  snprintf(filename,sizeof(filename),"phase3_matrix_n%04d_r%04d.txt",step,PIC::ThisThread);
  FILE* out=fopen(filename,"w");
  if (out==NULL) Fatal(__LINE__,"cannot open Phase-3 matrix dump");
  fprintf(out,"AMPS_ECSIM_MATRIX_1 %d %d %d %d %d %d %zu %.17g %d %d %ld %.17g %s\n",
      step,PIC::ThisThread,PIC::nTotalThreads,P.cells[0],P.cells[1],P.cells[2],S.R.size(),
      report.Tol,P.solver_max_iter,settings.MaxRestarts,report.nIterations,report.Rho,
      settings.Preconditioner.c_str());

  for (size_t local=0;local<S.R.size();local++) {
    const auto* row=solver->MatrixRowTable[local];
    // Compare the geometrically mapped columns to the owned row index used
    // by MultiplyVector, including columns received from other MPI ranks.
    // The geometry map follows periodic images back to the same physical
    // corner, so a stale or incorrectly routed column is a hard error here.
    if (3*row->CornerNode->LinearSolverUnknownVectorIndex+row->iVar!=(int)local
        || solver->SubdomainPartialRHS[local]!=S.b[local])
      Fatal(__LINE__,"Phase-3 dump row disagrees with the stored solver vector");
    const int begin=S.ptr[local],end=S.ptr[local+1];
    fprintf(out,"R %d %.17g %.17g %d\n",S.R[local],S.b[local],S.x[local],end-begin);
    for (int entry=begin;entry<end;entry++) {
      const int index=entry-begin;
      const auto& col=row->ElementDataTable[index];
      const int peer=col.Thread,slot=col.UnknownVectorIndex;
      if (peer<0 || peer>=peers || slot<0)
        Fatal(__LINE__,"Phase-3 dump column has an invalid solver owner/index");
      const bool owned=(peer==PIC::ThisThread);
      const long int offset=owned ? 3L*slot+col.iVar : slot;
      const long int size=owned ? S.R.size() : recv_counts[peer];
      if (offset>=size) Fatal(__LINE__,"Phase-3 dump column index exceeds its solver buffer");
      const int global=owned ? S.R[offset] : recv[recv_displs[peer]+offset]+col.iVar;
      if (global!=S.col[entry])
        Fatal(__LINE__,"Phase-3 dump column disagrees with solver owner/index");

      // A = A_vac + 4πθΔt M, in the assembled Gaussian field equation.
      // The unmodified A is replayed. A_vac is the static identity plus
      // discrete curl-curl coefficient. A-A_vac is also how the linked
      // BlockJacobiMass implementation reads the mass contribution.
      const double vacuum=row->Elements[index].MatrixElementParameterTable[0];
      fprintf(out,"C %d %.17g %.17g\n",S.col[entry],S.val[entry],vacuum);
    }
  }
  const int write_error=ferror(out);
  if (fclose(out)!=0 || write_error) Fatal(__LINE__,"Phase-3 matrix dump write failed");
}
