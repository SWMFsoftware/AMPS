/*
 * GCV-11 (provisional label) -- the ONLY place where the test names the Phase-1b ECSIM linear-solver
 * control API (src/pic/gyro/PHASE1B_SOLVER_DESIGN.md section 2).  main.cpp uses the small interface
 * GCV11::SolverAPI below, so adapting to the integrated names is a local change of this file.
 *
 * Build modes (_GCV11_SOLVER_API_, defined by gcv11_build_mode.h, which run_gcv11.sh writes into the build
 * tree's copy of this directory before Config.pl; without that file the BASELINE mode is compiled):
 *
 *   _GCV11_SOLVER_API_BASELINE_  pre-Phase-1b tree (the API does not exist).  Only the default
 *                                configuration (no Phase-1b setting touched) can run; it produces the
 *                                reference outputs of criterion (iv).  Report fields are "absent".
 *   _GCV11_SOLVER_API_PHASE1B_   integrated tree.  Applies the explicit LinearSolverSettings of a
 *                                configuration once before the first step and reads LinearSolverReport
 *                                after every solve.
 * (The Stage-1 compile-check SHIM branch was removed at integration, README section 16.)
 *
 * Read-only contract: nothing here modifies the linear system, the fields or the particles.  Apply() writes
 * only the settings object, once, before the first PIC::TimeStep().
 *
 * Integrated API (src/pic/pic.h, src/pic/ecsim/README.md section 5; README section 16 of this test):
 *   PIC::FieldSolver::Electromagnetic::ECSIM::LinearSolverSettings (cLinearSolverSettings): Tol (<= 0: EFieldTol),
 *     MaxIterPerCall (<= 0: EFieldIter), MaxRestarts, Preconditioner (LinearSolverPreconditioner::None,
 *     BlockJacobiMass, BlockJacobiFull), ResidualPolicy (LinearSolverResidualPolicy::Report, Warn, Error);
 *   ...::LinearSolverReport (cLinearSolverReport): Status (LinearSolverStatus), RelativeResidual, Tol (effective),
 *     nGmresCalls, nGmresIterations, nCallsAtIterationCap, RelativeResidualFirstCall, PreconditionerMinRcond,
 *     MaxRelativeResidual (run).
 * StoredSolution(): after SolveControlled() x (after P^-1 and all refinement steps) is in
 * SubdomainPartialUnknownsVector, unpacked once by ProcessFinalSolution with the same index as before.
 */

#ifndef _GCV11_SOLVER_API_H_
#define _GCV11_SOLVER_API_H_

#include <string>
#include <cmath>
#include <limits>

#define _GCV11_SOLVER_API_BASELINE_ 0
#define _GCV11_SOLVER_API_PHASE1B_  1

#if defined(__has_include)
#if __has_include("gcv11_build_mode.h")
#include "gcv11_build_mode.h"
#endif
#endif

#ifndef _GCV11_SOLVER_API_
#define _GCV11_SOLVER_API_ _GCV11_SOLVER_API_BASELINE_
#endif

#if _GCV11_SOLVER_API_ != _GCV11_SOLVER_API_BASELINE_ && _GCV11_SOLVER_API_ != _GCV11_SOLVER_API_PHASE1B_
#error "GCV11: unknown _GCV11_SOLVER_API_"
#endif

namespace GCV11 {
namespace SolverAPI {

  //settings of the Phase-1b solver control in a mode-independent form
  struct cSettings {
    bool valid=false;                          //true if read back from the production object
    double Tol=std::numeric_limits<double>::quiet_NaN();
    int MaxIterPerCall=-1;
    int MaxRestarts=-1;
    std::string Preconditioner="absent";       //None | BlockJacobiMass | BlockJacobiFull
    std::string ResidualPolicy="absent";       //Report | Warn | Error
  };

  //report of the last solve in a mode-independent form
  struct cReport {
    bool valid=false;
    double Rho=std::numeric_limits<double>::quiet_NaN();   //reported true relative residual ||b-Ax||/||b|| (final x)
    int nGmresCalls=-1;                                    //GMRES calls of the last solve (1 + restarts used)
    long nIterations=-1;                                   //GMRES iterations summed over those calls
    int Converged=-1;                                      //1: classified converged, 0: not converged, -1: absent
    double RunMaxRho=std::numeric_limits<double>::quiet_NaN();
    //information (not used by any criterion)
    std::string Status="absent";                           //production status name
    double Tol=std::numeric_limits<double>::quiet_NaN();   //effective Tol used by the last solve
    double RhoFirstCall=std::numeric_limits<double>::quiet_NaN();
    int nCallsAtCap=-1;
    double MinRcond=std::numeric_limits<double>::quiet_NaN();
  };

#if _GCV11_SOLVER_API_ == _GCV11_SOLVER_API_BASELINE_
  inline const char* ModeName() {return "BASELINE";}
  inline bool ApiAvailable() {return false;}
  inline bool Apply(const cSettings& s,std::string& err) {err="the Phase-1b solver API is absent in this build"; return false;}
  inline cSettings Read() {return cSettings();}
  inline cReport ReadReport() {return cReport();}
#else

  namespace LSNS=PIC::FieldSolver::Electromagnetic::ECSIM;
  inline const char* ModeName() {return "PHASE1B";}
  #define GCV11_PRECOND_T  PIC::FieldSolver::Electromagnetic::ECSIM::LinearSolverPreconditioner
  #define GCV11_POLICY_T   PIC::FieldSolver::Electromagnetic::ECSIM::LinearSolverResidualPolicy

  inline bool ApiAvailable() {return true;}

  inline bool Apply(const cSettings& s,std::string& err) {
    GCV11_PRECOND_T pc;
    GCV11_POLICY_T rp;

    if (s.Preconditioner=="None") pc=GCV11_PRECOND_T::None;
    else if (s.Preconditioner=="BlockJacobiMass") pc=GCV11_PRECOND_T::BlockJacobiMass;
    else if (s.Preconditioner=="BlockJacobiFull") pc=GCV11_PRECOND_T::BlockJacobiFull;
    else {err="unknown preconditioner "+s.Preconditioner; return false;}

    if (s.ResidualPolicy=="Report") rp=GCV11_POLICY_T::Report;
    else if (s.ResidualPolicy=="Warn") rp=GCV11_POLICY_T::Warn;
    else if (s.ResidualPolicy=="Error") rp=GCV11_POLICY_T::Error;
    else {err="unknown residual policy "+s.ResidualPolicy; return false;}

    LSNS::LinearSolverSettings.Tol=s.Tol;
    LSNS::LinearSolverSettings.MaxIterPerCall=s.MaxIterPerCall;
    LSNS::LinearSolverSettings.MaxRestarts=s.MaxRestarts;
    LSNS::LinearSolverSettings.Preconditioner=pc;
    LSNS::LinearSolverSettings.ResidualPolicy=rp;
    return true;
  }

  inline cSettings Read() {
    cSettings s;
    s.valid=true;
    s.Tol=LSNS::LinearSolverSettings.Tol;
    s.MaxIterPerCall=LSNS::LinearSolverSettings.MaxIterPerCall;
    s.MaxRestarts=LSNS::LinearSolverSettings.MaxRestarts;

    switch (LSNS::LinearSolverSettings.Preconditioner) {
    case GCV11_PRECOND_T::None: s.Preconditioner="None"; break;
    case GCV11_PRECOND_T::BlockJacobiMass: s.Preconditioner="BlockJacobiMass"; break;
    case GCV11_PRECOND_T::BlockJacobiFull: s.Preconditioner="BlockJacobiFull"; break;
    default: s.Preconditioner="unknown";
    }

    switch (LSNS::LinearSolverSettings.ResidualPolicy) {
    case GCV11_POLICY_T::Report: s.ResidualPolicy="Report"; break;
    case GCV11_POLICY_T::Warn: s.ResidualPolicy="Warn"; break;
    case GCV11_POLICY_T::Error: s.ResidualPolicy="Error"; break;
    default: s.ResidualPolicy="unknown";
    }

    return s;
  }

  inline cReport ReadReport() {
    cReport r;
    r.valid=true;
    const LSNS::cLinearSolverReport& R=LSNS::LinearSolverReport;
    r.Rho=R.RelativeResidual;
    r.nGmresCalls=R.nGmresCalls;
    r.nIterations=R.nGmresIterations;
    r.Converged=(R.Status==LSNS::LinearSolverStatus::Converged) ? 1 : 0;
    r.RunMaxRho=R.MaxRelativeResidual;
    r.Status=LSNS::LinearSolverStatusName(R.Status);
    r.Tol=R.Tol;
    r.RhoFirstCall=R.RelativeResidualFirstCall;
    r.nCallsAtCap=R.nCallsAtIterationCap;
    r.MinRcond=R.PreconditionerMinRcond;
    return r;
  }

  #undef GCV11_PRECOND_T
  #undef GCV11_POLICY_T
#endif

  //The final solution x of the last solve, as stored by the production solve, for one matrix row.
  //Pre-Phase-1b Solve() and integrated SolveControlled(): SubdomainPartialUnknownsVector, indexed exactly as
  //ProcessFinalSolution() is called (NodeUnknownVariableVectorLength*CornerNode->LinearSolverUnknownVectorIndex + iVar);
  //in SolveControlled() it holds x after P^-1 and all refinement steps (confirmed, README section 16).
  //Criterion (i-u) compares this value with the field the solve applied.
  template <class cSolver,class cRow>
  inline double StoredSolution(cSolver *solver,cRow *row) {
    return solver->SubdomainPartialUnknownsVector[3*row->CornerNode->LinearSolverUnknownVectorIndex+row->iVar];
  }

}
}

#endif //_GCV11_SOLVER_API_H_
