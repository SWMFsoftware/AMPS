#include "sphere_material_input.h"
#include "linear_solver_input.h"
#include "../pic.h"
#include "comoving_current.h"
#include "magnetic_diffusion.h"
#include "solver_config.h"
#include "spatial_filter.h"
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SolverConfig {

namespace {
LinearSolverInput linearSolverSelection;
}

const LinearSolverInput& LinearSolverSelection() {return linearSolverSelection;}

void BroadcastLinearSolverInput(LinearSolverInput& options) {
  using namespace AMPS::GMRES;
  // Keep this schema independent of the application-dependent option
  // packets and reject incompatible enum or version data on all ranks.
  // Version 3 adds the native-constrained-amr preconditioner (wire[9],
  // NativePreconditioner 0..2) and initial guess (wire[10], NativeInitialGuess 0..1).
  int wire[]{3,options.maxIterPerCall,options.maxRestarts,
      static_cast<int>(options.implementation),static_cast<int>(options.arithmetic.orthogonalization),
      static_cast<int>(options.arithmetic.dot),options.explicitImplementation,options.diagnostics,
      options.arithmetic.threads,static_cast<int>(options.nativePreconditioner),
      static_cast<int>(options.initialGuess)};
  constexpr int wireLength=sizeof(wire)/sizeof(wire[0]);
  MPI_Bcast(wire,wireLength,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  if (wire[0]!=3 || wire[1]<0 || wire[2]<-1 || wire[3]<0 || wire[3]>1 ||
      wire[4]<0 || wire[4]>1 || wire[5]<0 || wire[5]>2 ||
      wire[6]<0 || wire[6]>1 || wire[7]<0 || wire[7]>1 || wire[8]<1 ||
      wire[9]<0 || wire[9]>2 || wire[10]<0 || wire[10]>1)
    exit(__LINE__,__FILE__,"ECSIM_INVALID_LINEAR_SOLVER_WIRE");
  options={wire[1],wire[2],static_cast<Implementation>(wire[3]),
           {static_cast<Orthogonalization>(wire[4]),static_cast<DotOrder>(wire[5]),wire[8]},
           bool(wire[6]),bool(wire[7]),static_cast<NativePreconditioner>(wire[9]),
           static_cast<NativeInitialGuess>(wire[10])};
}

void ApplyLinearSolverInput(const LinearSolverInput& options) {
  if (options.arithmetic.threads>1) {
    int provided=0,initiator=0,actual=0;
    MPI_Query_thread(&provided);
    MPI_Is_thread_main(&initiator);
    bool valid=initiator && provided>=MPI_THREAD_FUNNELED &&
        options.implementation==AMPS::GMRES::Implementation::Amps &&
        options.arithmetic.orthogonalization==AMPS::GMRES::Orthogonalization::Cgs2Block4;
#ifdef _OPENMP
    const int requested=options.arithmetic.threads;
    valid=valid && !omp_get_dynamic() && omp_get_level()==0 &&
        requested<=omp_get_thread_limit() && requested<=omp_get_num_procs();
    if (valid) {
      // The process's normal OMP_NUM_THREADS can still be one. An
      // explicit team keeps the mover and matrix action fixed in a
      // comparison of different GMRES worker counts.
      #pragma omp parallel num_threads(requested)
      {
        #pragma omp master
        actual=omp_get_num_threads();
      }
    }
#endif
    int supported=valid && actual==options.arithmetic.threads;
    MPI_Allreduce(MPI_IN_PLACE,&supported,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
    if (!supported)
      exit(__LINE__,__FILE__,"ECSIM_GMRES_OPENMP_TEAM_UNAVAILABLE");
    std::fprintf(stderr,"ECSIM_GMRES_OPENMP rank=%d requested=%d actual=%d mpi_thread=%d\n",
                 ThisThread,options.arithmetic.threads,actual,provided);
  }
  linearSolverSelection=options;
  if (options.maxIterPerCall>0) LinearSolverSettings.MaxIterPerCall=options.maxIterPerCall;
  if (options.maxRestarts>=0) LinearSolverSettings.MaxRestarts=options.maxRestarts;
}

void ConfigureLinearSolverFromFile(const std::string& path) {
  namespace In=AMPS::Input;
  int valid=1;
  LinearSolverInput options;
  if (ThisThread==0) {
    In::Document document;
    auto status=In::ParseFile(path,&document);
    if (status.ok() && (document.root.blocks.size()!=1 || !document.root.assignments.empty()))
      status=In::Status::Error(path+": expected exactly one linear_solver: ecsim block");
    if (status.ok()) status=ParseLinearSolverBlock(document.root.blocks.front(),options);
    valid=status.ok();
    if (!valid) std::fprintf(stderr,"%s\n",status.message.c_str());
  }
  MPI_Bcast(&valid,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  if (!valid) exit(__LINE__,__FILE__,"ECSIM_INVALID_LINEAR_SOLVER_INPUT");
  BroadcastLinearSolverInput(options);
  ApplyLinearSolverInput(options);
}

namespace {
bool enabled=false;
unsigned long long solveCount=0;
std::string previous;

// External couplers can supply fields, a global dt and a grad-div blend.
// A standalone taper oracle assumes the uncoupled values. Reporting the
// actual compiled source of those data catches a build that happens to
// print the expected initial fields while using another coupling path.
const char* CouplerName() {
  switch (_PIC_COUPLER_MODE_) {
    case _PIC_COUPLER_MODE__OFF_: return "off";
    case _PIC_COUPLER_MODE__SWMF_: return "SWMF";
    case _PIC_COUPLER_MODE__DATAFILE_: return "datafile";
    case _PIC_COUPLER_MODE__FLUID_: return "FLUID";
    case _PIC_COUPLER_MODE__GEOPACK_: return "geopack";
    case _PIC_COUPLER_MODE__T96_: return "T96";
    case _PIC_COUPLER_MODE__T05_: return "T05";
    case _PIC_COUPLER_MODE__T01_: return "T01";
    case _PIC_COUPLER_MODE__TA15_: return "TA15";
    case _PIC_COUPLER_MODE__TA16_: return "TA16";
    case _PIC_COUPLER_MODE__KMAG_: return "KMAG";
    default: exit(__LINE__,__FILE__,"unknown ECSIM receipt coupler"); return nullptr;
  }
}
// The current response contains q_s*dt_s/(2*m_s*c) in its magnetic rotation.
// A local or species-dependent step can change that response even if the global
// field step printed below has the value expected by the fixture.
const char* StepMode() {
  switch (_SIMULATION_TIME_STEP_MODE_) {
    case _SINGLE_GLOBAL_TIME_STEP_: return "single-global";
    case _SINGLE_LOCAL_TIME_STEP_: return "single-local";
    case _SPECIES_DEPENDENT_GLOBAL_TIME_STEP_: return "species-global";
    case _SPECIES_DEPENDENT_LOCAL_TIME_STEP_: return "species-local";
    default: exit(__LINE__,__FILE__,"unknown ECSIM receipt timestep mode"); return nullptr;
  }
}
}
void Enable() { enabled=true; }
bool Enabled() { return enabled; }

void ObserveSolve() {
  if (!enabled) return;
  ++solveCount;
  // AMPS increments nMeshModificationCounter for rank-local construction
  // work, so the raw integers need not agree on a valid distributed mesh.
  // Publish a global epoch: first observed mesh is 1; a change on any rank
  // advances it once at the next solve. Keep the local counters for detecting
  // events rather than taking a maximum that could hide another rank's change.
  static const void* lastMesh=nullptr;
  static unsigned long lastCounter=0, epoch=0;
  const unsigned long localCounter=Mesh::mesh->nMeshModificationCounter;
  int meshChanged=lastMesh!=Mesh::mesh || lastCounter!=localCounter;
  MPI_Allreduce(MPI_IN_PLACE,&meshChanged,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (meshChanged) ++epoch;
  lastMesh=Mesh::mesh;
  lastCounter=localCounter;
  // The coefficient here was recorded by BuildMatrix. Reading the public
  // requested value would mislabel an old matrix after a parameter change.
  // theta fixes E^(n+theta)=(1-theta)E^n+theta E^(n+1) and dtTotal is the
  // increment used by the field solve. The A.1 card sets dtTotal directly
  // to 1/4 in its normalized units. A non-finite coefficient or nonpositive
  // dt cannot describe the operator that the scorer is meant to qualify.
  const double coefficient=AssembledCorrectionFactorDivE();
  if (!std::isfinite(dtTotal) || dtTotal<=0 || !std::isfinite(coefficient) || !std::isfinite(theta))
    exit(__LINE__,__FILE__,"invalid ECSIM solver configuration receipt");
  const auto estimator=ComovingCurrent::Selection();
  using Mode=ComovingCurrent::Mode;
  // F is the corner smoothing operator and chi is one at a corner with
  // represented plasma mass. Zero fill uses F(chi*u). Normalized support
  // divides by F(chi) where it is positive. Advective and support-normalized
  // share this velocity construction but have different prepared currents.
  // The estimator name and the dry-corner policy identify those two choices.
  const char* mask=estimator==Mode::Laboratory ? "none" :
      estimator==Mode::LocalSmoothed ? "require-positive" :
      estimator==Mode::ZeroFilled ? "zero-fill" : "normalize-support";
  // The lagged magnetic EMF is frozen before the electric solve. gauss_correction
  // denotes the displacement switch; corrCoeff is the assembled grad-div
  // blend. These can change independently in supported coupled applications.
  // Stencil and assembly identify the matrix rows used by GMRES. The mover,
  // B location and spatial filter specify which E and B the particles see.
  // An implicit current comparison assumes that push and solve use compatible
  // fields. Unit system and relativistic mode determine how the stored charge,
  // mass and velocity enter the rotation. Keep 17 significant decimal digits
  // so that every finite binary64 input round-trips through the JSON scorer.
  std::array<char,1024> payload{};
  const int n=std::snprintf(payload.data(),payload.size(),
      "\"mesh_generation\":%lu,\"estimator\":\"%s\",\"mask_policy\":\"%s\","
      "\"magnetic_emf\":\"%s\",\"gauss_correction\":\"%s\",\"theta\":%.17g,"
      "\"corrCoeff\":%.17g,\"stencil\":%d,\"full_orbit_mover\":\"%s\","
      "\"mesh_type\":\"%s\",\"b_location\":\"%s\",\"time_step_mode\":\"%s\","
      "\"ecsim_assembly\":\"%s\",\"unit_system\":\"%s\",\"relativistic_push\":%s,"
      "\"coupler\":\"%s\",\"spatial_filter\":\"%s\",\"dt\":%.17g",
      epoch,ComovingCurrent::Name(estimator),mask,MagneticDiffusion::Name(),
      DoDivECorrection ? "on" : "off",theta,coefficient,(int)_PIC_STENCIL_NUMBER_,
      Mover::EffectiveECSIMFullOrbitMover(),
      _AMR_MESH_TYPE_==_AMR_MESH_TYPE__UNIFORM_ ? "uniform" : "non_uniform",
      _PIC_FIELD_SOLVER_B_MODE_==_PIC_FIELD_SOLVER_B_CENTER_BASED_ ? "center" : "corner",
      StepMode(),_PIC_ECSIM_MODE_==_PIC_ECSIM_MODE_NEW_ ? "NEW" : "LEGACY",
      _PIC_FIELD_SOLVER_INPUT_UNIT_==_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ ? "NORM" : "SI",
      _PIC_PARTICLE_MOVER__RELATIVITY_MODE_==_PIC_MODE_ON_ ? "true" : "false",
      CouplerName(),SpatialFilter::EffectiveName(),dtTotal);
  if (n<0 || n>=static_cast<int>(payload.size()))
    exit(__LINE__,__FILE__,"ECSIM solver configuration receipt overflow");
  // Compare every round-trippable value on every solve. Checking only when
  // rank zero sees a change would silently miss a stale configuration on a
  // non-root rank. MPI transfers only this short audit record in opted-in runs.
  auto root=payload;
  MPI_Bcast(root.data(),root.size(),MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
  int different=std::strcmp(root.data(),payload.data())!=0;
  MPI_Allreduce(MPI_IN_PLACE,&different,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (different) exit(__LINE__,__FILE__,"ECSIM solver configuration disagreement across ranks");
  // The solve number belongs to the emitted event, outside the compared
  // payload. Putting it inside would print a new configuration every step
  // and would break the one-record-per-change scoring rule.
  if (previous!=payload.data()) {
    if (!ThisThread) std::printf("ECSIM_SOLVER_CONFIG_V1 {\"step\":%llu,%s}\n",solveCount,payload.data());
    previous=payload.data();
  }
}
}

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SphereMaterial {
namespace {
double epsilonRelative=1.;
bool configured=false,locked=false,reported=false;
}

Settings ReadInputFile(const std::string& path) {
  namespace In=AMPS::Input;
  int valid=1;
  Settings value;
  if (ThisThread==0) {
    In::Document document;
    auto status=In::ParseFile(path,&document);
    if (status.ok() && document.root.blocks.size()!=1)
      status=In::Status::Error(path+": expected exactly one material: sphere block");
    if (status.ok()) status=ParseBlock(document.root.blocks.front(),value);
    if (!status.ok()) {
      std::fprintf(stderr,"%s\n",status.message.c_str());
      std::fflush(stderr);
      valid=0;
    }
  }
  MPI_Bcast(&valid,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  if (!valid) exit(__LINE__,__FILE__,"ECSIM_SPHERE_MATERIAL_INVALID_INPUT");
  MPI_Bcast(&value.relativePermittivity,1,MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);
  int boundary=static_cast<int>(value.particleBoundary);
  MPI_Bcast(&boundary,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  value.particleBoundary=static_cast<SphereParticleBoundary::Policy>(boundary);
  int geometry=static_cast<int>(value.particleGeometry);
  MPI_Bcast(&geometry,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  value.particleGeometry=static_cast<SphereParticleBoundary::GeometryModel>(geometry);
  return value;
}

void Configure(const Settings& settings) {
  const double value=settings.relativePermittivity;
  // Direct API callers must agree just as readers of one broadcast .in do.
  // Reduce both extrema and the validity flag before accepting shared state.
  if (locked) exit(__LINE__,__FILE__,"ECSIM_SPHERE_MATERIAL_ALREADY_IN_USE");
  const bool valid=std::isfinite(value) && value>0.;
  double limits[]={valid ? value : 0.,valid ? -value : 0.,valid ? 0. : 1.};
  MPI_Allreduce(MPI_IN_PLACE,limits,3,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (limits[2]!=0 || limits[0]!=-limits[1])
    exit(__LINE__,__FILE__,"ECSIM_SPHERE_MATERIAL_INVALID_OR_INCONSISTENT_VALUE");
  epsilonRelative=value;
  SphereParticleBoundary::Select(settings.particleBoundary,settings.particleGeometry);
  configured=true;
}
double RelativePermittivity() { return epsilonRelative; }

void RequireMaxwellSupport() {
  // BuildMatrix uses a unit displacement-current coefficient, Ampere's law
  // advances E, and the existing Gauss diagnostic computes div_h(E).
  // A dielectric would require spatial D, div_h(D), and consistent interface
  // fluxes, including n.(D_out-D_in)=4*pi*sigma_free in Gaussian units.
  // Scaling the deposited free charge or only changing a diagnostic would
  // produce inconsistent fields and work. Keep this guard at assembly as
  // well as initialization for callers that enter via BuildMatrix directly.
  locked=true;
  if (epsilonRelative!=1.) {
    if (!ThisThread) {
      std::fprintf(stderr,"ECSIM_SPHERE_MATERIAL_UNSUPPORTED requested=%.17g units=dimensionless model=homogeneous-maxwell\n",epsilonRelative);
      std::fflush(stderr);
    }
    exit(__LINE__,__FILE__,"ECSIM_SPHERE_MATERIAL_UNSUPPORTED_NONUNITY");
  }
  if (!reported && (configured || SolverConfig::Enabled())) {
    const char* geometry=SphereParticleBoundary::Geometry()==SphereParticleBoundary::GeometryModel::Endpoint
        ? ",\"particle_geometry\":\"endpoint\"" : "";
    if (!ThisThread) std::printf("ECSIM_SPHERE_MATERIAL_V1 {\"relative_permittivity\":%.17g,\"units\":\"dimensionless\",\"operator\":\"homogeneous-maxwell\",\"particle_boundary\":\"%s\"%s}\n",
        epsilonRelative,SphereParticleBoundary::PolicyName(),geometry);
    reported=true;
  }
}
}
