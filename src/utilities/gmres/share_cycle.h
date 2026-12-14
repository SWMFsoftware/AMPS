// Adapter for one SHARE GMRES correction. SHARE has a process-global C
// callback and clears its output on entry. The caller must serialize use
// on the MPI initiating thread and retain the physical estimate outside
// the wrapper. Vectors passed here contain unique owned entries only.
#pragma once

#include "gmres.h"
#include "linear_solver_wrapper_c.h"
#include <mpi.h>

namespace AMPS::GMRES {

template<class Action>
int ShareCycle(const Action& action,Vector& rhs,Vector& correction,
               int length,double tolerance,MPI_Comm communicator) {
  // Each template instantiation has its own binding, with a common check
  // on the public binding at the ECSIM entry points. The Fortran call is
  // synchronous, so the context describes exactly one live adapter.
  struct State {
    const Action* action;
    int columns=0;
    Vector input,output;
  };
  static State* active=nullptr;
  if(active) throw std::logic_error("SHARE GMRES: nested correction");
  State state{&action,0,Vector(rhs.size()),Vector(rhs.size())};
  struct Binding {
    State*& slot;
    void (*saved)(double*,double*,int);
    ~Binding() {
      linear_solver_matvec_c=saved;
      slot=nullptr;
    }
  } binding{active,linear_solver_matvec_c};
  active=&state;
  linear_solver_matvec_c=[](double* in,double* out,int localSize) {
    auto& context=*active;
    std::copy_n(in,localSize,context.input.begin());
    (*context.action)(context.input,context.output);
    std::copy_n(context.output.begin(),localSize,out);
    ++context.columns;
  };

  // With internal preconditioning disabled, the dimension arguments
  // only describe the number of scalars on this rank. For a fixed right
  // preconditioner the caller can supply the action A P^{-1}.
  int nBlock=static_cast<int>(rhs.size());
  int nVar=1,nDim=3,nI=1,nJ=1,nK=1,verbose=0;
  MPI_Fint comm=MPI_Comm_c2f(communicator);
  double preconditioner=0.;
  linear_solver_wrapper("GMRES",&tolerance,&length,&nVar,&nDim,&nI,&nJ,&nK,
      &nBlock,&comm,rhs.data(),correction.data(),&preconditioner,nullptr,&verbose);
  return state.columns;
}

} // namespace AMPS::GMRES
