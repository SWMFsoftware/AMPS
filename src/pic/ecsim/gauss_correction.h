#pragma once
#include "periodic_gauss_projection.h"
#include "gauss_trial.h"
#include <cstdint>
#include <string>

// Experimental reference implementation on a small uniform host mesh.
// Each physical centre is numbered once. MPI replicates those centre arrays;
// only the rank owning a particle constructs its three displacement unknowns.
// Configure and InitializeHistory are collective. New or resumed trajectories
// must establish charge history before any physical push. Disabled by default.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussCorrection {
using Field=PeriodicGauss::Field;
using Vec=PeriodicGauss::Vec;
// A diagnostic or qualification region is a predeclared half-open box in
// physical centre indices. Regions may overlap. Each is scored separately.
struct Stratum {
  std::string name;
  PeriodicGauss::Index first, end;
  double absoluteUnsupported;
};
struct Settings {
  int movableSpecies=-1;
  double cadence=0;                 // physical code time; integral number of global steps
  double eta=.5,gamma=.51,maxCellFraction=1./64;
  double normalTolerance=1e-14,compatibilityTolerance=1e-10;
  int maxIterations=1024;
  double minDecreaseRatio=.25;
  int maxHalvings=6;
  bool protectSphere=false;          // exclude centres with contact support and freeze their markers
  Vec sphereCentre{};
  double sphereRadius=0;
  bool calibratedPilot=false;
  double absoluteUnsupported=0;      // independently calibrated L2(V) density allowance
  std::vector<Stratum> strata;       // layer or wake budgets in the same units
  // Opt-in, uniform bounded domain with one protected insulating sphere.
  // Solve a least-squares direction inside per-marker boxes before any
  // unconstrained CGLS call. All physical admission checks still run.
  bool sphereBoxDirection=false;
  // Optional second charged species for the bounded pilot. Each marker
  // still contributes one signed shape column and can move at most once.
  int additionalMovableSpecies=-1;
  // Three enables up to two extra scratch fits on an endpoint-limited
  // event. They share the box centred at the physical endpoint, the
  // original request and the single commit transaction.
  int passes=1;
  // Optional cut for the calibrated bounded reference pilot. Opportunity j
  // occurs after physical push k = j * stride and counts even if refused.
  // Evaluate the request at later scheduled pushes, but never fit or move
  // particles there. Zero represents the ordinary unlimited schedule.
  int lastCorrectionEvent=0;
};
struct Event {
  std::string status;
  int iterations=0;
  int passCount=1;
  double normalResidual=0;              // norm of the least-squares normal residual
  long long binChanges=0,knotChanges=0; // committed markers, counted once per category
  double unsupported=0,scale=0,postDepositError=0,fullRequestNorm=0,fullRequestError=0;
  Field linearChange,scratch;
  std::vector<Vec> displacement;    // physical owner traversal order, before the cap
  GaussTrial::Result trials;
};
inline void (*observeEvent)(const Event&)=nullptr;
// Read-only point immediately after building the physical request and before
// the first possible refusal. All arrays use unique physical centre order.
// The full signed request includes excluded cells. active is the tested
// centre support of the actual movable species at this instant. This observer
// does not trigger a new deposit, change history levels, or choose a direction.
struct RequestAudit {
  const Field &divE,&oldPlasma,&newPlasma,&fullRequest;
  const std::vector<int>& active;
};
inline void (*observeRequest)(std::uint64_t,const RequestAudit&)=nullptr;
// An owner-ordered copy for history verification. The two arrays remain
// separate so cancelling errors in the two stores cannot pass the audit.
struct ChargeLevel {
  Field plasma,retained;
};
ChargeLevel ReadChargeLevel(bool previous);
inline void (*observeHistory)(std::uint64_t,bool,const ChargeLevel&)=nullptr;
// Optional read-only witness of one tangent solve, before admission, capping,
// trial deposition or relocation. Requests and masks use the global physical
// centre ordering. Marker records and trial directions are local to each
// rank, in the same order. The direction is still unconstrained by geometry.
// All references remain valid only during the collective observer call.
struct LinearMarker {
  Vec position;
  double charge;
};
struct LinearAudit {
  const Field& request;
  const std::vector<int>& active;
  const std::vector<LinearMarker>& markers;
  const PeriodicGauss::Solution& solution;
};
inline void (*observeLinearAudit)(const LinearAudit&)=nullptr;
// Optional experiment hook between the converged tangent fit and the existing
// whole-event admission. A proposal may replace only the owner displacements
// of the movable species. The solver reconstructs their tangent image before
// geometry, true CIC re-deposition,
// descent, particle exchange and post-commit checks still run in CorrectSnapshot.
// `b` is zero on excluded rows. Region lists may overlap (domain and layers).
// The registered function is collective, including ranks owning no movers.
struct Region {std::vector<int> centres; double budget; std::string name;};
inline bool (*proposeDirection)(const std::vector<PeriodicGauss::Row>&,const Field&,
    const std::vector<Region>&,const Vec&,double,std::vector<Vec>&)=nullptr;
bool Enabled();
void Configure(const Settings& settings);
void InitializeHistory();            // fresh launch, after particle loading
void AfterExchange();                // exactly once per physical timestep
Event CorrectSnapshot();             // use already advanced charge history for a prescribed state
void AdvanceHistory();               // rotate once after each physical push, including off-cadence steps
}
