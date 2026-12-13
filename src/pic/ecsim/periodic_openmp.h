#ifndef AMPS_ECSIM_PERIODIC_OPENMP_H
#define AMPS_ECSIM_PERIODIC_OPENMP_H

#include <cstddef>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicOpenMP {

// Experimental controls are set by the periodic fast-wave fixture after
// checking the build. They are read-only during the particle and field step.
inline int depositPlanes=0; // zero preserves the original block partition
inline bool capDepositTeam=false;
inline std::size_t depositScratchLimit=static_cast<std::size_t>(-1);
inline bool cellMover=false;
inline bool selectiveFields=false;
inline bool omitSecondB=false;
inline bool trace=false;
inline int step=-1;
inline const char* site="startup";

// A scope names the caller of the shared ghost exchange, including the
// solver publication of midpoint E. All such exchanges are MPI-funneled.
struct Site {
  const char* previous;
  explicit Site(const char* name) : previous(site) { if (trace) site=name; }
  ~Site() { if (trace) site=previous; }
};

// The optional diagnostic observes the same physical-corner sums the
// native solver uses, on both sides of the additive boundary exchange.
inline void (*depositWitness)(bool afterExchange)=nullptr;

}
#endif
