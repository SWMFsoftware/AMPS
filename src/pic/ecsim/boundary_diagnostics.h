#ifndef AMPS_ECSIM_BOUNDARY_DIAGNOSTICS_H
#define AMPS_ECSIM_BOUNDARY_DIAGNOSTICS_H

// Host diagnostics for Phase 2 (D23-c, D24 and GCV-19). Install observers
// between time steps. The field observer runs serially and must only read
// solver state. The particle observer can run on multiple mover threads and
// must synchronize any writes to its own records. Mesh and vector pointers
// belong to the current call, so an observer copies anything it keeps.
#include <cstdint>
#include <array>
#include <limits>

namespace PIC {
namespace FieldSolver {
namespace Electromagnetic {
namespace ECSIM {
namespace BoundaryDiagnostics {

enum class Stage {
  DepositBegin,
  DepositSnapshot,
  DepositComplete,
  BeforeStartBC,
  AfterStartCenterB,
  AfterStartCornerB,
  AfterStartE,
  BeforeAssembly,
  AfterAssembly,
  AfterSolve,
  AfterSolveHalfE,
  BeforeNewCenterB,
  AfterNewCenterB,
  BeforeNewCornerB,
  AfterNewCornerB,
  BeforeAdvanceHalfE,
  AfterAdvanceHalfE,
  BeforeNewE,
  AfterNewE
};

enum class Callback {
  StartCenterB,
  StartCornerB,
  StartE,
  SolveHalfE,
  NewCenterB,
  NewCornerB,
  AdvanceHalfE,
  NewE,
  Count
};

struct CallbackChange {
  // Maxima over physical boundary samples, in the field buffer's units.
  // maxField uses both before and after, so a field raised from zero has
  // a finite relative change. A non-finite input is flagged separately.
  double maxChange=0.0;
  double maxField=0.0;
  bool called=false;
  bool finite=true;
  // A callback can be registered and invoked even when that field storage
  // is absent, for example a corner-B callback in a centre-B build.
  bool storageAvailable=false;

  double RelativeChange() const {
    if (!storageAvailable || !finite) return std::numeric_limits<double>::quiet_NaN();
    return maxField>0.0 ? maxChange/maxField : 0.0;
  }
};

struct BoundaryCallbackReport {
  std::array<CallbackChange,static_cast<unsigned>(Callback::Count)> changes{};
};

// The current ECSIM field step's completed callbacks on this MPI rank.
// The next field step replaces it. Global diagnostics reduce maxChange
// and maxField separately across ranks, then take their ratio.
const BoundaryCallbackReport &GetBoundaryCallbackReport();

// Deposit numbers start at one. Zero indicates a solve or push with no
// recorded deposit. A direct prescribed-field mover can have no solve.
using FieldObserver = void (*)(Stage stage,std::uint64_t deposit);
extern FieldObserver ObserveField;

enum class PushKind { GuidingCenter, FullOrbit };
using PushObserver = void (*)(std::uint64_t deposit,PushKind kind,long int ptr,int species,
    const double *x,const double *midpointVelocity,const cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* block);
extern PushObserver ObservePush;
// Read-only host witness of the full-orbit step before any boundary action.
// Use the actual gathered fields, endpoints and signed q*dt/m from this push.
// The mover uses dv = (q*dt/m)(E + v_mid x B) in its own velocity/field
// conventions. In particular there is no second unit conversion in observers.
using FullOrbitForceObserver = void (*)(long int ptr,int species,const double* x,
    const double* oldV,const double* newV,const double* E,const double* B,double qdtOverM,
    const cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* block);
inline FullOrbitForceObserver ObserveFullOrbitForce=nullptr;
// Successful GC responses already contain the signed phase-space Jacobian
// and |B| at the actual gather. An opt-in host observer can sample their
// ratio without another interpolation, field exchange, or particle update.
// The same callback can run concurrently on different particle threads.
enum class MarginSite { Deposit, Predictor };
using MarginObserver = void (*)(MarginSite,const double* position,double ratio);
extern MarginObserver ObserveMargin;
// Optional detailed observer. The Jacobian in the response uses the parallel
// velocity at the deposit, or its advanced value at the transport predictor.
// Report the three factors of B*par/|B| = 1 + (m/q) v_parallel tau / |B|
// from that same response, including a finite nonpositive Jacobian before
// its usual hard error. Observers may run on worker threads and must not
// initiate a collective (other ranks may have a perfectly valid response).
using MarginDetailObserver = void (*)(MarginSite,const double* position,double ratio,
    double parallelVelocity,double absB,double torsion);
extern MarginDetailObserver ObserveMarginDetail;
extern std::uint64_t SolveDeposit;

void Notify(Stage stage);

// Midpoint velocity is the response at the old half-step position. It is
// V_bar(E^{n+theta}) for GC and (v^n + v^{n+1})/2 for a full-orbit marker.
// The current is q w V_bar W_c(X^{n+1/2})/V with CIC weight W_c.
inline void RecordPush(PushKind kind,long int ptr,int species,const double *x,
    const double *midpointVelocity,const cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* block) {
  if (ObservePush!=nullptr) ObservePush(SolveDeposit,kind,ptr,species,x,midpointVelocity,block);
}

}
}
}
}
}

#endif
