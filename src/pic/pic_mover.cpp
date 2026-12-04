//  Copyright (C) 2002 Regents of the University of Michigan, portions used with permission 
//  For more information, see http://csem.engin.umich.edu/tools/swmf
//====================================================
//$Id$
//====================================================
//the functions that controls the particle motion

#include "pic.h"
#include "ecsim/gc_magnetization.h"
#include <cfloat>

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <unordered_map>
#include <utility>
#include <vector>

// OPENMP=on adds -fopenmp without necessarily selecting AMPS's separate
// _COMPILATION_MODE__HYBRID_ configuration.  pic.h includes omp.h for HYBRID,
// but CommitTempParticleMovingListsToFirstCellParticleTable() below also uses
// the OpenMP runtime whenever the compiler defines _OPENMP.  Include the runtime
// declarations for that supported build combination; the guard keeps serial
// builds independent of the OpenMP headers and library.
#if defined(_OPENMP)
#include <omp.h>
#endif

// This implementation requires a species-local timestep and either a
// spatially global weight or one species-dependent weight stored in each
// block.  In the local-weight case the face conversion below includes the
// full W_old/W_new factor as well as dt_new/dt_old.  A particle's individual
// correction c is deliberately unchanged at the face: it multiplies both the
// incoming and outgoing carriers and therefore cancels from the required
// residual-resampling multiplicity.  CloneParticle() copies c with the rest
// of the record.  CUDA continuation sweeps are not implemented yet; failing
// at compile time is safer than silently dropping the uncompleted trajectory.
#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
#if _SIMULATION_TIME_STEP_MODE_ != _SPECIES_DEPENDENT_LOCAL_TIME_STEP_
#error "Local-timestep flux resampling requires SpeciesLocalTimeStep"
#endif
#if (_SIMULATION_PARTICLE_WEIGHT_MODE_ != _SINGLE_GLOBAL_PARTICLE_WEIGHT_) && \
    (_SIMULATION_PARTICLE_WEIGHT_MODE_ != _SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_) && \
    (_SIMULATION_PARTICLE_WEIGHT_MODE_ != _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_)
#error "Local-timestep flux resampling requires a supported global or species-local particle weight"
#endif
#if _CUDA_MODE_ == _ON_
#error "Local-timestep flux-resampling continuation is not implemented for CUDA"
#endif
#if _PIC_FIELD_LINE_MODE_ == _PIC_MODE_ON_
#error "Local-timestep flux-resampling continuation requires a spatial AMR mover"
#endif
#if _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_
#error "Local-timestep flux-resampling continuation is not implemented for periodic boundaries"
#endif
#endif

PIC::Mover::fProcessOutsideDomainParticles PIC::Mover::ProcessOutsideDomainParticles=NULL;
PIC::Mover::fProcessTriangleCutFaceIntersection PIC::Mover::ProcessTriangleCutFaceIntersection=NULL;
PIC::Mover::fFindMovingSurfaceIntersection
    PIC::Mover::FindMovingSurfaceIntersection=NULL;
double PIC::Mover::MovingSurfaceInjectionTimeOffsetS=
    std::numeric_limits<double>::quiet_NaN();
PIC::Mover::fProcessMovingSurfaceIntersection
    PIC::Mover::ProcessMovingSurfaceIntersection=NULL;

// Applications that do not need an in-flight event leave this complete set
// NULL.  Keeping the pointers in generic core state (rather than compiling a
// comet-specific branch) makes the legacy mover byte-for-byte unchanged up to
// the one predictable null test and avoids any random-number consumption.
PIC::Mover::fQueryTrajectoryEvent PIC::Mover::QueryTrajectoryEvent=NULL;
PIC::Mover::fAdvanceTrajectoryEvent PIC::Mover::AdvanceTrajectoryEvent=NULL;
PIC::Mover::fProcessTrajectoryEvent PIC::Mover::ProcessTrajectoryEvent=NULL;

// Pointer-mode begins with the same mover used by the canonical legacy macro.
// This is initialization of the dispatch mechanism, not a physical-model
// selection: applications may replace it explicitly during initialization.
PIC::Mover::fSpeciesDependentParticleMover
PIC::Mover::UserDefinedParticleMover =
    PIC::Mover::UniformWeight_UniformTimeStep_noForce_TraceTrajectory_SecondOrder;

int PIC::Mover::BackwardTimeIntegrationMode=_PIC_MODE_OFF_;

// Reserved dynamically in Init_BeforeParser() only for builds that enable the
// algorithm.  RequestDataStorage() appends this double to the normal particle
// record, so both buffered and unbuffered MPI exchange carry it automatically.
long int PIC::Mover::LocalTimeStepRemainderOffset=-1;
PIC::Mover::cLocalTimeStepFluxDiagnostic
    PIC::Mover::LocalTimeStepFluxDiagnostic={};

namespace {
PIC::Mover::fSpeciesDependentParticleMover LocalTimeStepValidationMover=NULL;

// Return the first strictly positive intersection of a Cartesian ray with a
// sphere.  DIM1 spherical symmetry stores only radius in the AMR tree, but
// the particle state remains a three-component Cartesian vector.  Computing
// both roots from fresh coefficients for each face avoids two subtle errors
// in the historical inline code: the coefficients for the inner face were
// sign-mutated and then reused for the outer face, and transverse position
// components were omitted from the quadratic.
bool GetFirstPositiveSphereIntersection(const double *position,
    const double *velocity,double radius,double maximumTime,double &time) {
  const double a=velocity[0]*velocity[0]+velocity[1]*velocity[1]+
      velocity[2]*velocity[2];
  if (!(a>0.0)) return false;

  const double b=2.0*(position[0]*velocity[0]+
      position[1]*velocity[1]+position[2]*velocity[2]);
  const double c=position[0]*position[0]+position[1]*position[1]+
      position[2]*position[2]-radius*radius;
  const double discriminant=b*b-4.0*a*c;
  if (!(discriminant>0.0)) return false;

  // The q form retains precision when b and sqrt(discriminant) nearly cancel.
  const double root=std::sqrt(discriminant);
  const double q=-0.5*(b+std::copysign(root,b));
  double candidates[2]={q/a,std::numeric_limits<double>::infinity()};
  if (q!=0.0) candidates[1]=c/q;

  double first=maximumTime;
  bool found=false;
  for (double candidate:candidates) {
    if (candidate>0.0 && candidate<first) {
      first=candidate;
      found=true;
    }
  }
  if (found) time=first;
  return found;
}

// Convert a Cartesian state at a DIM1 spherical-symmetry face to the local
// radial frame used by the particle record.  Only DIM position components are
// stored by ParticleBuffer, so in DIM1 cloning a pre-normalized Cartesian
// state would discard y and z while retaining an unrotated velocity.  That
// inconsistent clone can appear on the wrong side of an MPI ownership face
// and cross the same face a second time.  Normalizing before clone allocation
// gives the original and every sibling identical, complete DIM1 state.
void NormalizeSphericalParticleState(double *position,double *velocity) {
  const double radius=std::sqrt(position[0]*position[0]+
      position[1]*position[1]+position[2]*position[2]);
  if (!(radius>1.0e-20)) return;

  const double nx=position[0]/radius;
  const double ny=position[1]/radius;
  const double nz=position[2]/radius;
  const double transverse=std::sqrt(nx*nx+ny*ny);
  double cosZ=1.0,sinZ=0.0,cosY=0.0,sinY=nz;
  if (transverse>1.0e-20) {
    cosZ=nx/transverse;
    sinZ=ny/transverse;
    cosY=transverse;
  }

  const double localVelocity[3]={
      cosY*cosZ*velocity[0]+cosY*sinZ*velocity[1]+sinY*velocity[2],
      -sinZ*velocity[0]+cosZ*velocity[1],
      -sinY*cosZ*velocity[0]-sinY*sinZ*velocity[1]+cosY*velocity[2]};
  for (int dimension=0;dimension<3;dimension++)
    velocity[dimension]=localVelocity[dimension];
  position[0]=radius;
  position[1]=0.0;
  position[2]=0.0;
}
}

void PIC::Mover::ResetLocalTimeStepFluxDiagnostic(bool enable) {
  LocalTimeStepFluxDiagnostic=cLocalTimeStepFluxDiagnostic{};
  LocalTimeStepFluxDiagnostic.Enabled=enable;
}

void PIC::Mover::SetLocalTimeStepValidationMover(
    fSpeciesDependentParticleMover mover) {
#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  if (mover!=NULL)
    exit(__LINE__,__FILE__,
        "local-timestep validation mover override requires an MPI-only build");
#endif
  LocalTimeStepValidationMover=mover;
#else
  if (mover!=NULL)
    exit(__LINE__,__FILE__,
        "local-timestep validation mover requested while resampling is off");
  LocalTimeStepValidationMover=NULL;
#endif
}

double PIC::Mover::GetLocalTimeStepRemainderFraction(
    PIC::ParticleBuffer::byte *particleData) {
#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
  double fraction;
  std::memcpy(&fraction,particleData+LocalTimeStepRemainderOffset,
      sizeof(fraction));
  return fraction;
#else
  (void)particleData;
  return 0.0;
#endif
}

void PIC::Mover::SetLocalTimeStepRemainderFraction(double fraction,
    PIC::ParticleBuffer::byte *particleData) {
#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
  std::memcpy(particleData+LocalTimeStepRemainderOffset,&fraction,
      sizeof(fraction));
#else
  // Calls with zero are harmless initialization in a legacy build.  A
  // non-zero value would mean that a caller expects continuation storage even
  // though the feature was compiled out, which must not pass unnoticed.
  if (fraction!=0.0)
    exit(__LINE__,__FILE__,
        "local-timestep continuation storage is not enabled");
  (void)particleData;
#endif
}

#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
namespace {
// Prepare a particle population for transfer from oldNode to newNode.  The
// caller has already integrated exactly to the common face and nudged the
// position into newNode.  This routine changes only statistical multiplicity
// and the unused mover interval; it never perturbs velocity, so number, mass,
// momentum, and kinetic-energy flux all obey the same expectation value.
//
// A model particle in the old block represents the rate W_old/dt_old.  One
// model particle in the new block represents W_new/dt_new.  Therefore the
// required expected destination multiplicity is
//
//   mu = (W_old/dt_old)/(W_new/dt_new)
//      = W_old*dt_new/(W_new*dt_old).
//
// With a spatially global weight for each species, W_old=W_new and the ratio
// reduces to dt_new/dt_old.  With species-local block weights, this full
// expression is essential: using only the timestep ratio would change the
// represented physical flux whenever the statistical weight changes across
// the face.
bool PrepareLocalTimeStepFaceTransfer(long int ptr,int species,
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *oldNode,
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *newNode,
    double *position,double *velocity,double &remainingTime,
    std::vector<long int> &clones) {
  if (oldNode==NULL || oldNode->block==NULL ||
      newNode==NULL || newNode->block==NULL) {
    exit(__LINE__,__FILE__,
        "local-timestep face transfer requires both adjacent blocks");
  }

  const double oldTimeStep=oldNode->block->GetLocalTimeStep(species);
  const double newTimeStep=newNode->block->GetLocalTimeStep(species);
  const double oldWeight=oldNode->block->GetLocalParticleWeight(species);
  const double newWeight=newNode->block->GetLocalParticleWeight(species);
  if (!(oldTimeStep>0.0) || !std::isfinite(oldTimeStep) ||
      !(newTimeStep>0.0) || !std::isfinite(newTimeStep) ||
      !(oldWeight>0.0) || !std::isfinite(oldWeight) ||
      !(newWeight>0.0) || !std::isfinite(newWeight)) {
    exit(__LINE__,__FILE__,
        "invalid timestep or particle weight at local-timestep block face");
  }

  PIC::ParticleBuffer::byte *particleData=
      PIC::ParticleBuffer::GetParticleDataPointer(ptr);
  double individualCorrection=1.0;
#if _INDIVIDUAL_PARTICLE_WEIGHT_MODE_ == _INDIVIDUAL_PARTICLE_WEIGHT_ON_
  individualCorrection=
      PIC::ParticleBuffer::GetIndividualStatWeightCorrection(particleData);
  if (!(individualCorrection>0.0) ||
      !std::isfinite(individualCorrection)) {
    exit(__LINE__,__FILE__,
        "invalid individual weight correction at local-timestep block face");
  }
#endif

  const double meanMultiplicity=
      oldWeight*newTimeStep/(newWeight*oldTimeStep);
  if (!(meanMultiplicity>0.0) || !std::isfinite(meanMultiplicity) ||
      meanMultiplicity>static_cast<double>(
          std::numeric_limits<long int>::max()-1)) {
    exit(__LINE__,__FILE__,
        "invalid stochastic multiplicity at local-timestep block face");
  }

  // Residual (floor-plus-Bernoulli) resampling is unbiased for every particle
  // and has lower variance than drawing an unrestricted Poisson count.  It
  // naturally implements Russian roulette when mu<1 and cloning when mu>1.
  const double integerPart=std::floor(meanMultiplicity);
  const double residualProbability=meanMultiplicity-integerPart;
  long int destinationMultiplicity=static_cast<long int>(integerPart);
  if (rnd()<residualProbability) destinationMultiplicity++;

  // Accumulate face-local represented rates before roulette can delete the
  // source particle.  For a physical moment q, residual resampling has
  // Var[sum(K*q*W_new/dt_new)] = p(1-p)*(q*W_new/dt_new)^2 per source.  These
  // sums let the regression compare the actual production mover against its
  // analytic Monte Carlo uncertainty without inferring crossings afterward.
  if (PIC::Mover::LocalTimeStepFluxDiagnostic.Enabled) {
    PIC::Mover::cLocalTimeStepFluxDiagnostic &diagnostic=
        PIC::Mover::LocalTimeStepFluxDiagnostic;
    // c is fixed during face transfer.  It cancels from meanMultiplicity but
    // must remain in every physical diagnostic carrier; the corresponding
    // residual-resampling variance therefore contains c^2 through the square
    // of outgoingRate.
    const double incomingRate=
        oldWeight*individualCorrection/oldTimeStep;
    const double outgoingRate=
        newWeight*individualCorrection/newTimeStep;
    const double mass=PIC::MolecularData::GetMass(species);
    const double probabilityVariance=
        residualProbability*(1.0-residualProbability);
    const double energy=0.5*mass*(velocity[0]*velocity[0]+
        velocity[1]*velocity[1]+velocity[2]*velocity[2]);
    double internalEnergy=0.0;
#if _PIC_INTERNAL_DEGREES_OF_FREEDOM_MODE_ == _PIC_MODE_ON_
    if (PIC::IDF::nTotalRotationalModes[species]>0)
      internalEnergy+=PIC::IDF::GetRotE(particleData);
    for (int mode=0;mode<PIC::IDF::nTotalVibtationalModes[species];mode++)
      internalEnergy+=PIC::IDF::GetVibE(mode,particleData);
#endif

    diagnostic.FaceTransferCount++;
    diagnostic.DestinationParticleCount+=destinationMultiplicity;
    if (destinationMultiplicity==0) diagnostic.RouletteDeletionCount++;
    if (destinationMultiplicity>1)
      diagnostic.CloneCount+=destinationMultiplicity-1;

    diagnostic.IncomingNumberFlux+=incomingRate;
    diagnostic.OutgoingNumberFlux+=destinationMultiplicity*outgoingRate;
    diagnostic.NumberFluxVariance+=probabilityVariance*outgoingRate*outgoingRate;

    diagnostic.IncomingMassFlux+=incomingRate*mass;
    diagnostic.OutgoingMassFlux+=destinationMultiplicity*outgoingRate*mass;
    diagnostic.MassFluxVariance+=probabilityVariance*
        outgoingRate*outgoingRate*mass*mass;

    for (int dimension=0;dimension<3;dimension++) {
      const double momentum=mass*velocity[dimension];
      diagnostic.IncomingMomentumFlux[dimension]+=incomingRate*momentum;
      diagnostic.OutgoingMomentumFlux[dimension]+=
          destinationMultiplicity*outgoingRate*momentum;
      diagnostic.MomentumFluxVariance[dimension]+=probabilityVariance*
          outgoingRate*outgoingRate*momentum*momentum;
    }

    diagnostic.IncomingKineticEnergyFlux+=incomingRate*energy;
    diagnostic.OutgoingKineticEnergyFlux+=
        destinationMultiplicity*outgoingRate*energy;
    diagnostic.KineticEnergyFluxVariance+=probabilityVariance*
        outgoingRate*outgoingRate*energy*energy;

    diagnostic.IncomingInternalEnergyFlux+=
        incomingRate*internalEnergy;
    diagnostic.OutgoingInternalEnergyFlux+=
        destinationMultiplicity*outgoingRate*internalEnergy;
    diagnostic.InternalEnergyFluxVariance+=probabilityVariance*
        outgoingRate*outgoingRate*internalEnergy*internalEnergy;
  }

  if (destinationMultiplicity==0) {
    PIC::ParticleBuffer::DeleteParticle(ptr);
    return false;
  }

  // Preserve the fractional progress through a block step.  remainingTime is
  // the unused old-block interval because the mover subtracted the exact face
  // flight time before calling this routine.
  const double oldRemainingFraction=remainingTime/oldTimeStep;
  remainingTime*=newTimeStep/oldTimeStep;
  double remainingFraction=remainingTime/newTimeStep;
  const double fractionTolerance=64.0*std::numeric_limits<double>::epsilon();
  if (remainingFraction<0.0 ||
      remainingFraction>1.0+fractionTolerance ||
      !std::isfinite(remainingFraction)) {
    exit(__LINE__,__FILE__,
        "invalid remaining-step fraction at local-timestep block face");
  }
  if (remainingFraction>1.0) remainingFraction=1.0;
  if (PIC::Mover::LocalTimeStepFluxDiagnostic.Enabled) {
    const double invariantError=
        std::fabs(remainingFraction-oldRemainingFraction);
    if (invariantError>PIC::Mover::LocalTimeStepFluxDiagnostic.
        MaximumRemainderInvariantError)
      PIC::Mover::LocalTimeStepFluxDiagnostic.
          MaximumRemainderInvariantError=invariantError;
  }

  PIC::ParticleBuffer::SetX(position,particleData);
  PIC::ParticleBuffer::SetV(velocity,particleData);
  PIC::Mover::SetLocalTimeStepRemainderFraction(
      remainingFraction,particleData);

  // Allocate siblings now, while all state is exactly at the interface.  They
  // are inserted after the original reaches the common mover epilogue.  Every
  // sibling receives a new tracker identity but otherwise has identical
  // physical state; later stochastic collisions/chemistry decorrelate them.
  for (long int copy=1;copy<destinationMultiplicity;copy++) {
    const long int clone=PIC::ParticleBuffer::GetNewParticle();
    PIC::ParticleBuffer::byte *cloneData=
        PIC::ParticleBuffer::GetParticleDataPointer(clone);
    PIC::ParticleBuffer::CloneParticle(cloneData,particleData);
#if _PIC_PARTICLE_TRACKER_MODE_ == _PIC_MODE_ON_
    PIC::ParticleTracker::InitParticleID(cloneData);
#endif
    clones.push_back(clone);
  }

  return true;
}
}
#endif


double ** PIC::Mover::E_Corner = NULL;
double ** PIC::Mover::B_Corner = NULL;
double ** PIC::Mover::B_Center = NULL;
cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> ** PIC::Mover::lastNode_E_corner=NULL;
cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> ** PIC::Mover::lastNode_B_center=NULL;
cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> ** PIC::Mover::lastNode_B_corner=NULL;

//the description of the boundaries of the block faces
_TARGET_DEVICE_ _CUDA_MANAGED_ PIC::Mover::cExternalBoundaryFace PIC::Mover::ExternalBoundaryFaceTable[6]={
    {{-1.0,0.0,0.0}, {0,0,0}, {0,1,0},{0,0,1},{0,0,0}, 0.0,0.0}, {{1.0,0.0,0.0}, {1,0,0}, {0,1,0},{0,0,1},{0,0,0}, 0.0,0.0},
    {{0.0,-1.0,0.0}, {0,0,0}, {1,0,0},{0,0,1},{0,0,0}, 0.0,0.0}, {{0.0,1.0,0.0}, {0,1,0}, {1,0,0},{0,0,1},{0,0,0}, 0.0,0.0},
    {{0.0,0.0,-1.0}, {0,0,0}, {1,0,0},{0,1,0},{0,0,0}, 0.0,0.0}, {{0.0,0.0,1.0}, {0,0,1}, {1,0,0},{0,1,0},{0,0,0}, 0.0,0.0}
};

int PIC::Mover::MoverDataLength=0;
PIC::Datum::cDatumStored PIC::Mover::MoverData;

//====================================================
// Install the callback used by pointer-mode particle dispatch.  A null mover
// cannot satisfy the list-ownership contract and would defer a configuration
// error until the first particle is encountered, so reject it at setup time.
void PIC::Mover::SetUserDefinedParticleMover(
    fSpeciesDependentParticleMover mover) {
  if (mover == NULL) {
    exit(__LINE__, __FILE__,
         "Error: a null user-defined particle mover cannot be installed");
  }

  UserDefinedParticleMover = mover;
}

namespace {
struct FullOrbitDispatch {
  const char* mover;
  const char* route;
};

const char* FullOrbitCallee(PIC::Mover::fSpeciesDependentParticleMover mover) {
  using namespace PIC::Mover;
  if (mover == static_cast<fSpeciesDependentParticleMover>(Lapenta2017)) return "Lapenta2017";
  if (mover == Boris) return "Boris";
  if (mover == UniformWeight_UniformTimeStep_noForce_TraceTrajectory_SecondOrder) return "force-free";
  return "other";
}

FullOrbitDispatch ResolveECSIMFullOrbitDispatch() {
  using namespace PIC::Mover;
  // Follow MoveParticles in order. A manager or field-line list takes
  // precedence even in a build with the specialized Lapenta loop compiled.
  if (_PIC_MOVER_INTEGRATOR_MODE_ == _PIC_MOVER_INTEGRATOR_MODE__OFF_) return {"off","disabled"};
  if (UserDefinedMoverManager != nullptr) return {"unverified","manager"};
  if (_PIC_PARTICLE_LIST_ATTACHING_ == _PIC_PARTICLE_LIST_ATTACHING_FL_SEGMENT_ &&
      _PIC_FIELD_LINE_MODE_ == _PIC_MODE_ON_) return {"field-line","field-line"};
#if _CUDA_MODE_ == _ON_
  return {"Lapenta2017","gpu"};
#elif _PIC_MOVER__MPI_MULTITHREAD_ == _PIC_MODE_ON_ && _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  return {"Lapenta2017","mpi-multithread"};
#else
  // All other paths reach DispatchParticleMover. Evolving a GC species
  // bypasses this particular choice; only the full-orbit path is reported.
#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
  if (LocalTimeStepValidationMover != nullptr) return {FullOrbitCallee(LocalTimeStepValidationMover),"validation-callback"};
#endif
#if _PIC_PARTICLE_MOVER_LEGACY_SETTINGS_ == _PIC_MODE_ON_
  // Applications can replace the entire function-like dispatch macro
  // independently of MoverIntegratorMode. The declared callee then cannot
  // certify the push. Compare the expanded call sites, including argument
  // order; a custom wrapper requires separate qualification. This string
  // check has fixed inputs per executable and lives outside particle loops.
#define AMPS_STRINGIZE_IMPL(...) #__VA_ARGS__
#define AMPS_STRINGIZE(...) AMPS_STRINGIZE_IMPL(__VA_ARGS__)
  static const bool canonical = std::strcmp(
      AMPS_STRINGIZE(_PIC_PARTICLE_MOVER__MOVE_PARTICLE_TIME_STEP_(p,t,n)),
      AMPS_STRINGIZE(_PIC_PARTICLE_MOVER__COMPILED_INTEGRATOR_(p,t,n))) == 0;
  // A legacy dispatch can be callable with three arguments without having
  // the exact callback type (overloads and default arguments are allowed).
  // Identify the expanded callee here, and use pointer equality only in the
  // branches that actually dispatch through a typed callback.
  const char* callee=AMPS_STRINGIZE(_PIC_PARTICLE_MOVER__COMPILED_INTEGRATOR_);
#undef AMPS_STRINGIZE
#undef AMPS_STRINGIZE_IMPL
  if (!canonical) return {"unverified","legacy-override"};
  if (std::strcmp(callee,"PIC::Mover::Lapenta2017")==0) return {"Lapenta2017","legacy"};
  if (std::strcmp(callee,"PIC::Mover::Boris")==0) return {"Boris","legacy"};
  if (std::strcmp(callee,"PIC::Mover::UniformWeight_UniformTimeStep_noForce_TraceTrajectory_SecondOrder")==0)
    return {"force-free","legacy"};
  return {"other","legacy"};
#else
  return {FullOrbitCallee(UserDefinedParticleMover),"callback"};
#endif
#endif
}
}

const char* PIC::Mover::EffectiveECSIMFullOrbitMover() {
  return ResolveECSIMFullOrbitDispatch().mover;
}

const char* PIC::Mover::EffectiveECSIMFullOrbitMoverRoute() {
  return ResolveECSIMFullOrbitDispatch().route;
}

void PIC::Mover::RequireECSIMFullOrbitMover() {
  // Deposit and push must represent the same full-orbit midpoint velocity.
  // In solver units, at x^(n+1/2), Lapenta advances
  //   vbar = v^n + (q dt/2m) [E^(n+theta) + vbar x B^n / c],
  //   v^(n+1) = 2 vbar - v^n.
  // Deposit eliminates vbar through the same local 3x3 rotation, producing
  // Jbar_g = sum_p(q*w/V) W_g vbar = Jhat_g + sum_h M_gh E_h^(n+theta).
  // The Gaussian form above uses the physical charge q and represented
  // particle count w separately. Jumping to a generic force provider can
  // change the time level or the fields seen by the particles even when the
  // two rotation formulae agree for constant prescribed fields. Verify the
  // dispatch before using either the study receipt or the comoving source.
  const auto dispatch=ResolveECSIMFullOrbitDispatch();
  if (std::strcmp(dispatch.mover,"Lapenta2017")!=0) {
    char reason[192];
    std::snprintf(reason,sizeof(reason),
        "ECSIM full-orbit mover mismatch: expected Lapenta2017; resolved %s via %s",
        dispatch.mover,dispatch.route);
    exit(__LINE__,__FILE__,reason);
  }
}

//====================================================
// Centralize every ordinary one-particle mover invocation.  The return value
// of both legacy and callback movers is intentionally discarded here, exactly
// as it was at all historical macro call sites: particle survival, deletion,
// migration staging, and list insertion are performed by the mover itself.
// This wrapper changes only how the mover function is selected.
void PIC::Mover::DispatchParticleMover(
    long int ptr, double localTimeStep,
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node,
    PIC::FieldSolver::Electromagnetic::ECSIM::GCFieldStencilCache* cache) {
#if (_PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_) && \
    (_PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_)
  // Guiding-centre (GC) species with the ECSIM field solver (src/pic/gyro/PHASE1_DESIGN.md sections 2.5, 3, 4).
  // The ECSIM deposit (non-AVX ProcessCell) puts every marker of a GC species into the implicit solve through
  // the GC response (V_hat, A) of src/pic/gyro/gc_implicit_response.h.  The only push that produces the current
  // assumed by that solve is PIC::GYROKINETIC::Mover_ECSIM_Implicit (same kernel, X, B memory, v_par and mu), so
  // a GC marker is routed to it here, before the legacy macro or the user-defined callback below: any other mover
  // (Lapenta2017, Boris, the explicit GC movers, an application callback) would break the consistency
  // J_solve = J_push.  This branch also covers the injection paths that call DispatchParticleMover with a
  // partial interval; Mover_ECSIM_Implicit stops the run for those (a partial GC push is not consistent with
  // the implicit deposit).  All other particles take the unchanged path below.  The block is compiled only in
  // ECSIM builds with _PIC_GYROKINETIC_MODEL_MODE_ ON, so every other build is unchanged.
  if (PIC::GYROKINETIC::IsGuidingCenterSpecies(PIC::ParticleBuffer::GetI(ptr))==true) {
    (void)PIC::GYROKINETIC::Mover_ECSIM_ImplicitWithStencilCache(ptr,localTimeStep,node,cache);
    return;
  }
#endif
#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
  if (LocalTimeStepValidationMover!=NULL) {
    (void)LocalTimeStepValidationMover(ptr,localTimeStep,node);
    return;
  }
#endif
#if _PIC_PARTICLE_MOVER_LEGACY_SETTINGS_ == _PIC_MODE_ON_
  _PIC_PARTICLE_MOVER__MOVE_PARTICLE_TIME_STEP_(ptr, localTimeStep, node);
#else
  // SetUserDefinedParticleMover() disallows null assignments, and the static
  // default above makes the pointer valid before application initialization.
  (void)UserDefinedParticleMover(ptr, localTimeStep, node);
#endif
}

//====================================================
//init the particle mover
void PIC::Mover::Init_BeforeParser(){
#if _PIC_FORCE_CUT_SURFACE_MODE_ == _PIC_MODE_ON_
  ForceCutSurface::RegisterStorage();
#endif
#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
  // This call precedes ParticleBuffer::Init().  Appending the field here keeps
  // the default AMPS particle record unchanged when the algorithm is off and
  // ensures that MPI packing, restart images, and cloning all include the
  // continuation fraction when it is on.
  PIC::ParticleBuffer::RequestDataStorage(LocalTimeStepRemainderOffset,
      sizeof(double));
#endif

  if (_PIC_MOVER_INTEGRATOR_MODE_ == _PIC_MOVER_INTEGRATOR_MODE__GUIDING_CENTER_) {
    GuidingCenter::Init_BeforeParser();
  }

  if (MoverDataLength!=0) {
    long int offset=PIC::Mesh::cDataCenterNode_static_data::totalAssociatedDataLength;
    MoverData.SetDatum(MoverDataLength,"",false);
    MoverData.activate(offset,NULL);  
    PIC::Mesh::cDataCenterNode_static_data::totalAssociatedDataLength=offset;
  }
}

void PIC::Mover::Init() {
  if(ForceCutSurface::IsStorageRegistered())ForceCutSurface::ValidateConfiguration();
  // A preview without a commit callback, or a commit callback without the
  // preview that limits the segment, can either duplicate an event across an
  // MPI face or mutate a particle after it has passed the event point.  Reject
  // partial installation during initialization, before a zero-particle run
  // could otherwise hide the invalid setup.
  const int trajectoryEventCallbackCount=
      (QueryTrajectoryEvent!=NULL ? 1 : 0)+
      (AdvanceTrajectoryEvent!=NULL ? 1 : 0)+
      (ProcessTrajectoryEvent!=NULL ? 1 : 0);
  if (trajectoryEventCallbackCount!=0 && trajectoryEventCallbackCount!=3)
    exit(__LINE__,__FILE__,
        "trajectory-event mover requires all three callbacks or none");

  // check if guiding center motion is used
  if (_PIC_MOVER_INTEGRATOR_MODE_ == _PIC_MOVER_INTEGRATOR_MODE__GUIDING_CENTER_) {
    GuidingCenter::Init();
  }
  //verify that the user-defined function for processing of the particles that leave the domain is defined
  if (_PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ == _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__USER_FUNCTION_) {
    if (ProcessOutsideDomainParticles==NULL) exit(__LINE__,__FILE__,"Error: ProcessOutsideDomainParticles is not initiated. Function that process particles that leave the computational domain is not set");
  }

  //the description of the boundaries of the block faces
  if (PIC::Mesh::mesh==NULL) exit(__LINE__,__FILE__,"Error: PIC::Mesh::mesh needs to be generated for the following initializations");
  if (PIC::Mesh::MeshTableLength!=1) exit(__LINE__,__FILE__,"Error: initialization is not implemented for MeshTableLength!=1");

  //rootTree->xmin/xmax have _MESH_DIMENSION_ elements. The inactive Cartesian coordinates of a DIM1/DIM2
  //domain are zero (in DIM1 spherical symmetry the movers keep x=(r,0,0)), so the domain has no extent there.
  auto DomainLimit=[](int idim,bool MaxSide) {
    if (idim>=_MESH_DIMENSION_) return 0.0;
    return (MaxSide==true) ? PIC::Mesh::mesh->rootTree->xmax[idim] : PIC::Mesh::mesh->rootTree->xmin[idim];
  };

  for (int nface=0;nface<6;nface++) {
    double cE0=0.0,cE1=0.0;

    for (int idim=0;idim<3;idim++) {
      ExternalBoundaryFaceTable[nface].x0[idim]=DomainLimit(idim,ExternalBoundaryFaceTable[nface].nX0[idim]!=0);

      cE0+=pow(DomainLimit(idim,!(ExternalBoundaryFaceTable[nface].e0[idim]+ExternalBoundaryFaceTable[nface].nX0[idim]<0.5))-ExternalBoundaryFaceTable[nface].x0[idim],2);
      cE1+=pow(DomainLimit(idim,!(ExternalBoundaryFaceTable[nface].e1[idim]+ExternalBoundaryFaceTable[nface].nX0[idim]<0.5))-ExternalBoundaryFaceTable[nface].x0[idim],2);
    }

    ExternalBoundaryFaceTable[nface].lE0=sqrt(cE0);
    ExternalBoundaryFaceTable[nface].lE1=sqrt(cE1);
  }
}

//====================================================
//the default function for the particle acceleration
void PIC::Mover::TotalParticleAcceleration_default(double *accl,int spec,long int ptr,double *x,double *v,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>  *startNode) {
  for (int idim=0;idim<3;idim++) accl[idim]=0.0;
}
//====================================================
//Set B for B_Center/B_Corner
#if  _PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
_TARGET_HOST_ _TARGET_DEVICE_ 
void PIC::Mover::SetBlock_B(double *B_C,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> * node,int MagneticField_RelativeOffset,int ElectricField_RelativeOffset) {
  using namespace PIC::FieldSolver::Electromagnetic::ECSIM;  

  if (!node->block) return;

#if  _PIC_FIELD_SOLVER_B_MODE_== _PIC_FIELD_SOLVER_B_CENTER_BASED_ 
  //  if (node == PIC::Mover::lastNode_B_center[threadId]) return;
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && !defined(__CUDA_ARCH__)
  const bool filterParticleFields=SpatialFilter::IsEnabled();
#endif

  for (int k=-_GHOST_CELLS_Z_;k<_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) {
    for (int j=-_GHOST_CELLS_Y_;j<_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++)  {
      for (int i=-_GHOST_CELLS_X_;i<_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
        int LocalCenterId = _getCenterNodeLocalNumber(i,j,k);
        if (!node->block->GetCenterNode(LocalCenterId)) continue; 
        const char* associated=node->block->GetCenterNode(LocalCenterId)->GetAssociatedDataBufferPointer();
        const double* ptr=reinterpret_cast<const double*>(associated+MagneticField_RelativeOffset+PrevBOffset);
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && !defined(__CUDA_ARCH__)
        // Lapenta reads the previous magnetic buffer (B^n) after Faraday
        // rotates the offsets. Filter this level, without changing the
        // trilinear centre gather or the mover's velocity update.
        if (filterParticleFields) ptr=SpatialFilter::Magnetic(associated,PrevBOffset);
#endif
        memcpy(&B_C[LocalCenterId*3],ptr,3*sizeof(double));
      }
    }
  }

#elif  _PIC_FIELD_SOLVER_B_MODE_== _PIC_FIELD_SOLVER_B_CORNER_BASED_  

  for (int k=0;k<=_BLOCK_CELLS_Z_;k++) {
    for (int j=0;j<=_BLOCK_CELLS_Y_;j++)  {
      for (int i=0;i<=_BLOCK_CELLS_X_;i++) {
        int LocalCornerId = _getCornerNodeLocalNumber(i,j,k);
        if (!node->block->GetCornerNode(LocalCornerId)) continue; 
        char *offset=node->block->GetCornerNode(LocalCornerId)->GetAssociatedDataBufferPointer()+ElectricField_RelativeOffset+OffsetB_corner;
        double * ptr =  (double*)(offset+PrevBOffset);
        memcpy(&B_C[LocalCornerId*3],ptr,3*sizeof(double));
      }
    }
  }
#else 
  exit(__LINE__,__FILE__,"Error: with the given configutaion the function should not be called at all");
#endif
} 


void PIC::Mover::SetBlock_B(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> * node) {
  double *B_Center=NULL,*B_Corner=NULL;

  if (!node->block) return;
  int threadId = 0;

#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  threadId = omp_get_thread_num();
#endif

  switch (_PIC_FIELD_SOLVER_B_MODE_) {
  case _PIC_FIELD_SOLVER_B_CENTER_BASED_ :
    SetBlock_B(PIC::Mover::B_Center[threadId],node,PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset,PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
    break;
  case _PIC_FIELD_SOLVER_B_CORNER_BASED_:
    SetBlock_B(PIC::Mover::B_Corner[threadId],node,PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset,PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
    break;
  }
}

//====================================================
//Set E for E_Corner
_TARGET_HOST_ _TARGET_DEVICE_
void PIC::Mover::SetBlock_E(double *E_Corner,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> * node,int ElectricField_RelativeOffset){
  using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
  if (!node->block) return;

#if _PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && !defined(__CUDA_ARCH__)
  const bool filterParticleFields=SpatialFilter::IsEnabled();
#endif
  for (int k=-_GHOST_CELLS_Z_;k<=_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) {
    for (int j=-_GHOST_CELLS_Y_;j<=_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++)  {
      for (int i=-_GHOST_CELLS_X_;i<=_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
        int LocalCornerId = _getCornerNodeLocalNumber(i,j,k);
        if (!node->block->GetCornerNode(LocalCornerId)) continue;
        const char* associated=node->block->GetCornerNode(LocalCornerId)->GetAssociatedDataBufferPointer();
        const double* ptr=reinterpret_cast<const double*>(associated+ElectricField_RelativeOffset+OffsetE_HalfTimeStep);
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && !defined(__CUDA_ARCH__)
        // The mover interpolates F E^{n+theta} with its ordinary CIC shape;
        // the field solve applies the corresponding F^T to its moment.
        if (filterParticleFields) ptr=SpatialFilter::Electric(associated,OffsetE_HalfTimeStep);
#endif
        memcpy(&E_Corner[LocalCornerId*3],ptr,3*sizeof(double));
      }
    }
  }
#else 
  exit(__LINE__,__FILE__,"Error: with the given configuraion the function sgould not be called at all");
#endif
} 

void PIC::Mover::SetBlock_E(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> * node) {
  int threadId = 0;

#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  threadId = omp_get_thread_num();
#endif

#if _PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  //  if (node == PIC::Mover::lastNode_E_corner[threadId]) return;
  //   PIC::Mover::lastNode_E_corner[threadId]=node;

  SetBlock_E(PIC::Mover::E_Corner[threadId],node,PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
#else
  exit(__LINE__,__FILE__,"Error: with the given configuraion the function sgould not be called at all");
#endif
}

#endif

//====================================================
//launch multi-threaded Lapenta particle mover
#if _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
void LapentaMultiThreadedMover(int this_thread_id,int thread_id_table_size) {
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node,**BlockTable=PIC::DomainBlockDecomposition::BlockTable;
  int nlocal_blocks=PIC::DomainBlockDecomposition::nLocalBlocks;

  static Thread::Sync::cBarrier barrier_middle(thread_id_table_size);
  double MolMass[_TOTAL_SPECIES_NUMBER_],ElectricChargeTable[_TOTAL_SPECIES_NUMBER_],TimeStepTable[_TOTAL_SPECIES_NUMBER_];

  memcpy(MolMass,PIC::MolecularData::MolMass,sizeof(double)*_TOTAL_SPECIES_NUMBER_);
  memcpy(ElectricChargeTable,PIC::MolecularData::ElectricChargeTable,sizeof(double)*_TOTAL_SPECIES_NUMBER_);
  memcpy(TimeStepTable,PIC::ParticleWeightTimeStep::GlobalTimeStep,sizeof(double)*_TOTAL_SPECIES_NUMBER_);

  if (_SIMULATION_TIME_STEP_MODE_ != _SINGLE_GLOBAL_TIME_STEP_) exit(__LINE__,__FILE__,"Error: that function is valid only for _SIMULATION_TIME_STEP_MODE_ == _SINGLE_GLOBAL_TIME_STEP_");

  int ParticleDataLength=PIC::ParticleBuffer::ParticleDataLength;
  PIC::ParticleBuffer::byte *ParticleData,*ParticleDataBuffer=PIC::ParticleBuffer::ParticleDataBuffer;
  long int ParticleList,ptr;
  int s;
  double LocalTimeStep;

  chrono::high_resolution_clock::time_point start_time;
  PIC::Mesh::cDataBlockAMR *block;

  double E_corner[(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1)*3];
  double B_C[(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1)*3];
  double B_corner[(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1)*3];

  PIC::Mover::cLapentaInputData data;

  data.E_Corner=E_corner;
  data.B_C=B_C;
  data.MolMass=MolMass;
  data.ElectricChargeTable=ElectricChargeTable;
  data.TimeStepTable=TimeStepTable;
  data.ParticleDataLength=ParticleDataLength;
  data.ParticleDataBuffer=ParticleDataBuffer;
  data.mesh=PIC::Mesh::mesh;


  //shift particle locations
  static Thread::Sync::cBarrier barrier(thread_id_table_size);
  static atomic<int> iblock_max;
  int iblock,iblock_max_thread;
  int increment;

  iblock_max=0;
  barrier.Sync();

  increment=nlocal_blocks/(10*thread_id_table_size);
  if (increment==0) increment=nlocal_blocks/(5*thread_id_table_size);
  if (increment==0) increment=nlocal_blocks/thread_id_table_size;
  if (increment==0) increment=1;


  do {

    iblock=iblock_max.fetch_add(increment);
    iblock_max_thread=iblock+increment;
    if (iblock_max_thread>nlocal_blocks) iblock_max_thread=nlocal_blocks;


    for (;iblock<iblock_max_thread;iblock++)  {
      start_time=chrono::high_resolution_clock::now();
      node=BlockTable[iblock];
      data.node=node;

      if ((block=node->block)==NULL) continue;

#if  _PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
      PIC::Mover::SetBlock_E(E_corner,node,PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
      PIC::Mover::SetBlock_B(B_C,node,PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset,PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
#endif

      for (int i=0;i<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;i++) {
        ParticleList=block->FirstCellParticleTable[i];

#if (_PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_) && (_PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_)
        PIC::FieldSolver::Electromagnetic::ECSIM::GCFieldStencilCache cellStencilCache;
#endif
        while (ParticleList!=-1) {
          ptr=ParticleList;
          ParticleData=_GetParticleDataPointer(ptr,ParticleDataLength,ParticleDataBuffer);
          ParticleList=PIC::ParticleBuffer::GetNext(ParticleData);

#if (_PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_) && (_PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_)
          // GC species: the push that matches the implicit GC deposit (see PIC::Mover::DispatchParticleMover).
          // The function enforces _SINGLE_GLOBAL_TIME_STEP_ above, so the interval is TimeStepTable[0]; the
          // list protocol of Mover_ECSIM_Implicit includes the _PIC_MOVER__MPI_MULTITHREAD_ (atomic) insertion.
          if (PIC::GYROKINETIC::IsGuidingCenterSpecies(PIC::ParticleBuffer::GetI(ParticleData))==true) {
            PIC::GYROKINETIC::Mover_ECSIM_ImplicitWithStencilCache(ptr,TimeStepTable[0],node,&cellStencilCache);
            continue;
          }
#endif

          PIC::Mover::Lapenta2017(ParticleData,ptr,&data);
        }
      }

      //update time counter
if (_PIC_DYNAMIC_LOAD_BALANCING_MODE_ == _PIC_DYNAMIC_LOAD_BALANCING_EXECUTION_TIME_)
      node->ParallelLoadMeasure+=(chrono::duration_cast<chrono::duration<double>>(chrono::high_resolution_clock::now()-start_time)).count();
    }
  }
  while (iblock_max_thread<nlocal_blocks);

  barrier_middle.Sync();

  //update the particle lists
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> **DomainBoundaryLayerNodesList=PIC::Mesh::mesh->DomainBoundaryLayerNodesList;
  int ThisThread=PIC::ThisThread;

  for (int thread=0;thread<PIC::Mesh::mesh->nTotalThreads;thread++) if (thread!=ThisThread) {
    node=DomainBoundaryLayerNodesList[thread];
    int node_cnt=0;

    for (;node!=NULL;node=node->nextNodeThisThread,node_cnt++) if (node_cnt%thread_id_table_size==this_thread_id) {
      if ((block=node->block)==NULL) continue;

      for (int i=0;i<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;i++) {
        block->FirstCellParticleTable[i]=block->tempParticleMovingListTable[i];
        block->tempParticleMovingListTable[i]=-1;
      }
    }
  }

  for (int iblock=0;iblock<nlocal_blocks;iblock++) if (iblock%thread_id_table_size==this_thread_id) {
    node=BlockTable[iblock];

    if ((block=node->block)==NULL) continue;

    for (int i=0;i<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;i++) {
      block->FirstCellParticleTable[i]=block->tempParticleMovingListTable[i];
      block->tempParticleMovingListTable[i]=-1;
    }
  }
}
#endif


//====================================================
//launch multi-threaded Lapenta particle mover
#if _CUDA_MODE_ == _ON_

_TARGET_DEVICE_ _CUDA_MANAGED_   double E_corner[(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1)*3];
_TARGET_DEVICE_ _CUDA_MANAGED_   double B_C[(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1)*3];
_TARGET_DEVICE_ _CUDA_MANAGED_   double B_corner[(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1)*3];

void LapentaMultiThreadedMoverGPU() {
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node,**BlockTable=PIC::DomainBlockDecomposition::BlockTable;
  int nlocal_blocks=PIC::DomainBlockDecomposition::nLocalBlocks;

#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
  // Guiding-centre species are not supported by the GPU particle mover (src/pic/gyro/PHASE1_DESIGN.md, scope):
  // the device lambdas below call Lapenta2017 for every particle, which is not the push that matches the GC
  // deposit, and the GC species table is host memory.  The check is made on the host, before any particle is
  // moved, for every species flagged as GC.
  for (int s=0;s<PIC::nTotalSpecies;s++) if (PIC::GYROKINETIC::IsGuidingCenterSpecies(s)==true) {
    char msg[512];

    snprintf(msg,sizeof(msg),"Error: species %d is a guiding-centre species: guiding-centre species are not supported by the GPU particle mover "
        "(LapentaMultiThreadedMoverGPU); the implicit GC push PIC::GYROKINETIC::Mover_ECSIM_Implicit is host-only",s);
    exit(__LINE__,__FILE__,msg);
  }
#endif

  int this_thread_id=0,thread_id_table_size=1;
  double MolMass[_TOTAL_SPECIES_NUMBER_],ElectricChargeTable[_TOTAL_SPECIES_NUMBER_],TimeStepTable[_TOTAL_SPECIES_NUMBER_];

  memcpy(MolMass,PIC::MolecularData::MolMass,sizeof(double)*_TOTAL_SPECIES_NUMBER_);
  memcpy(ElectricChargeTable,PIC::MolecularData::ElectricChargeTable,sizeof(double)*_TOTAL_SPECIES_NUMBER_);
  memcpy(TimeStepTable,PIC::ParticleWeightTimeStep::GlobalTimeStep,sizeof(double)*_TOTAL_SPECIES_NUMBER_);

  if (_SIMULATION_TIME_STEP_MODE_ != _SINGLE_GLOBAL_TIME_STEP_) exit(__LINE__,__FILE__,"Error: that function is valid only for _SIMULATION_TIME_STEP_MODE_ == _SINGLE_GLOBAL_TIME_STEP_");

  int ParticleDataLength=PIC::ParticleBuffer::ParticleDataLength;
  PIC::ParticleBuffer::byte *ParticleData,*ParticleDataBuffer=PIC::ParticleBuffer::ParticleDataBuffer;
  long int ParticleList,ptr;
  int s;
  double LocalTimeStep;

  chrono::high_resolution_clock::time_point start_time;
  PIC::Mesh::cDataBlockAMR *block;

  PIC::Mover::cLapentaInputData data;



  data.E_Corner=E_corner;
  data.B_C=B_C;
  data.MolMass=PIC::MolecularData::MolMass;
  data.ElectricChargeTable=PIC::MolecularData::ElectricChargeTable;
  data.TimeStepTable=PIC::ParticleWeightTimeStep::GlobalTimeStep;
  data.ParticleDataLength=PIC::ParticleBuffer::ParticleDataLength;
  data.ParticleDataBuffer=PIC::ParticleBuffer::ParticleDataBuffer;
  data.mesh=PIC::Mesh::mesh;



  //shift particle locations
  static atomic<int> iblock_max;
  int iblock,iblock_max_thread;
  int increment;

  iblock_max=0;

  increment=nlocal_blocks/(10*thread_id_table_size);
  if (increment==0) increment=nlocal_blocks/(5*thread_id_table_size);
  if (increment==0) increment=nlocal_blocks/thread_id_table_size;
  if (increment==0) increment=1;


  auto ProcessParticleListGPU = [=] _TARGET_DEVICE_ (PIC::Mover::cLapentaInputData* data_table,int MagneticField_RelativeOffset,int ElectricField_RelativeOffset,int ThisThread) {
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node;
    int i,j,k,icell,iblock,iblock_last=-1;
    long int ParticleList;
    PIC::ParticleBuffer::byte *ParticleData;

#ifdef __CUDA_ARCH__
    int id=blockIdx.x*blockDim.x+threadIdx.x;
    int increment=gridDim.x*blockDim.x;
#else
    int id=0,increment=1;
#endif

    PIC::Mover::cLapentaInputData* data=data_table+id;

    long int _CUDA_SHARED_ ParticleProcessTable[_CUDA_THREADS_];
    long int  ptr;

    int icell_max=PIC::DomainBlockDecomposition::nLocalBlocks*_BLOCK_CELLS_Z_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_X_;
    int inode,inode_last=-1;

    for (inode=blockIdx.x;inode<PIC::DomainBlockDecomposition::nLocalBlocks;inode+=gridDim.x) {
      int i,j,k,icell,ii;
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[inode];

      if ((node->block==NULL)||(node->Thread!=ThisThread)) continue;

#if  _PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
      PIC::Mover::SetBlock_E(data->E_Corner,node,ElectricField_RelativeOffset);
      PIC::Mover::SetBlock_B(data->B_C,node,MagneticField_RelativeOffset,ElectricField_RelativeOffset);
#endif

      for (icell=0;icell<_BLOCK_CELLS_Z_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_X_;icell++) {
        ii=icell;

        k=ii/(_BLOCK_CELLS_Y_*_BLOCK_CELLS_X_);
        ii=ii%(_BLOCK_CELLS_Y_*_BLOCK_CELLS_X_);

        j=ii/_BLOCK_CELLS_X_;
        i=ii%_BLOCK_CELLS_X_;


        ptr=node->block->FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];

#ifdef __CUDA_ARCH__
        __syncthreads();
#endif


        if (ptr>=0) while(true) {
          if (threadIdx.x==0) {
            for (int ip=0;ip<blockDim.x;ip++) {
              ParticleProcessTable[ip]=ptr;

              if (ptr!=-1) {
                ptr=PIC::ParticleBuffer::GetNext(ptr);
              }
              else {
                for (ip++;ip<blockDim.x;ip++) ParticleProcessTable[ip]=-1;
                break;
              }
            }
          }

#ifdef __CUDA_ARCH__
          __syncthreads();
#endif

          if (ParticleProcessTable[0]==-1) break;

          if (ParticleProcessTable[threadIdx.x]!=-1) {
            data->node=node;

            ParticleData=_GetParticleDataPointer(ParticleProcessTable[threadIdx.x],ParticleDataLength,ParticleDataBuffer);
            PIC::Mover::Lapenta2017(ParticleData,ParticleProcessTable[threadIdx.x],data);
          }

#ifdef __CUDA_ARCH__
          __syncthreads();
#endif
        }      
      }
    }
  };


  auto ProcessParticleList = [=] _TARGET_HOST_ _TARGET_DEVICE_ (PIC::Mover::cLapentaInputData* data_table,int MagneticField_RelativeOffset,int ElectricField_RelativeOffset) {
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node;
    int i,j,k,icell,iblock,iblock_last=-1;
    long int ParticleList,ptr;
    PIC::ParticleBuffer::byte *ParticleData;

#ifdef __CUDA_ARCH__
    int id=blockIdx.x*blockDim.x+threadIdx.x;
    int increment=gridDim.x*blockDim.x;
#else
    int id=0,increment=1;
#endif

    PIC::Mover::cLapentaInputData* data=data_table+id;

    for (int ipart=id;ipart<PIC::ParticleBuffer::NAllPart;ipart+=increment) {
      ptr=PIC::ParticleBuffer::ParticlePopulationTable[ipart].ptr;
      icell=PIC::ParticleBuffer::ParticlePopulationTable[ipart].icell;

      PIC::DomainBlockDecomposition::GetIcell2Ijk(i,j,k,iblock,icell);

      node=BlockTable[iblock];
      data->node=node;

      if (_PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_) {
        if (iblock!=iblock_last) {
          PIC::Mover::SetBlock_E(data->E_Corner,node,ElectricField_RelativeOffset);
          PIC::Mover::SetBlock_B(data->B_C,node,MagneticField_RelativeOffset,ElectricField_RelativeOffset);

          iblock_last=iblock;
        }
      }

#ifdef __CUDA_ARCH__
      __syncwarp;
#endif

      ParticleData=_GetParticleDataPointer(ptr,ParticleDataLength,ParticleDataBuffer);
      ParticleList=PIC::ParticleBuffer::GetNext(ParticleData);

      PIC::Mover::Lapenta2017(ParticleData,ptr,data);

#ifdef __CUDA_ARCH__
      __syncwarp;
#endif
    }
  };


  int data_table_length=_CUDA_BLOCKS_*_CUDA_THREADS_;
  PIC::Mover::cLapentaInputData *data_table=NULL;

  amps_malloc_managed<PIC::Mover::cLapentaInputData> (data_table,data_table_length);

  for (int i=0;i<data_table_length;i++) {
    PIC::Mover::cLapentaInputData *data=data_table+i;

    data->E_Corner=NULL,data->B_C=NULL;

    amps_malloc_managed<double>(data->E_Corner,(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1)*3);
    amps_malloc_managed<double>(data->B_C,(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1)*3);

    data->MolMass=PIC::MolecularData::MolMass;
    data->ElectricChargeTable=PIC::MolecularData::ElectricChargeTable;
    data->ParticleUnits=PIC::FieldSolver::Electromagnetic::ECSIM::Units::ActiveParticleUnits();
    data->TimeStepTable=PIC::ParticleWeightTimeStep::GlobalTimeStep;
    data->ParticleDataLength=PIC::ParticleBuffer::ParticleDataLength;
    data->ParticleDataBuffer=PIC::ParticleBuffer::ParticleDataBuffer;
    data->mesh=PIC::Mesh::mesh;
  }


#if _CUDA_MODE_ == _OFF_
  ProcessParticleList(data_table,PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset,PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
#else
  kernel_4<<<_CUDA_BLOCKS_,_CUDA_THREADS_>>>(ProcessParticleListGPU,data_table,PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset,PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset,PIC::ThisThread); 
  cudaDeviceSynchronize();
#endif

  for (int i=0;i<data_table_length;i++) {
    PIC::Mover::cLapentaInputData *data=data_table+i;

    amps_free_managed(data->E_Corner);
    amps_free_managed(data->B_C);
  }

  amps_free_managed(data_table);

  //update the particle lists
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> **DomainBoundaryLayerNodesList=PIC::Mesh::mesh->DomainBoundaryLayerNodesList;
  int ThisThread=PIC::ThisThread;

  for (int thread=0;thread<PIC::Mesh::mesh->nTotalThreads;thread++) if (thread!=ThisThread) {
    node=DomainBoundaryLayerNodesList[thread];
    int node_cnt=0;

    for (;node!=NULL;node=node->nextNodeThisThread,node_cnt++) if (node_cnt%thread_id_table_size==this_thread_id) {
      if ((block=node->block)==NULL) continue;

      for (int i=0;i<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;i++) {
        block->FirstCellParticleTable[i]=block->tempParticleMovingListTable[i];
        block->tempParticleMovingListTable[i]=-1;
      }
    }
  }

  for (int iblock=0;iblock<nlocal_blocks;iblock++) if (iblock%thread_id_table_size==this_thread_id) {
    node=BlockTable[iblock];

    if ((block=node->block)==NULL) continue;

    for (int i=0;i<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;i++) {
      block->FirstCellParticleTable[i]=block->tempParticleMovingListTable[i];
      block->tempParticleMovingListTable[i]=-1;
    }
  }
}
#endif

//====================================================
//move all existing particles
//====================================================
//Sparse sweep of the particle lists (see pic.h: PIC::Mover::SparseParticleLists)
//
//In _COMPILATION_MODE__MPI_ a time step sweeps the particle lists of every block three times: MoveParticles() pops
//the particles from FirstCellParticleTable of all local blocks (PIC::DomainBlockDecomposition::BlockTable), the
//list update swaps FirstCellParticleTable and tempParticleMovingListTable of all local and subdomain boundary layer
//blocks, and ExchangeParticleData() looks for the particles in all boundary layer blocks. That is O(blocks) memory
//traffic per step whatever the number of particles.
//
//The 'hint' is a set of blocks that can hold particles. A restricted sweep is exact when all particles are known
//to be in the hint blocks, which is verified by counting: every list element is an allocated particle, so if the
//lists of the hint blocks hold PIC::ParticleBuffer::NAllPart particles, no other list holds a particle, and the
//full sweep would do nothing for the other blocks. The hint blocks are processed in the order of the full sweep
//(BlockTable and DomainBoundaryLayerNodesList orders), so the particles are moved, updated and sent in the same order.
//
//  MoveParticles():  the hint (the blocks where the particles were after the previous step and the blocks that received
//                    particles in the particle exchange) is verified with the FirstCellParticleTable lists; if a particle
//                    is created during the restricted sweep (PIC::ParticleBuffer::nParticleAllocationCounter changes) the
//                    sweep continues as the full sweep from the next block on. During the sweep, the block that holds each
//                    moved particle (the block containing its new location) is collected.
//  the list update:  the collected blocks are verified with the tempParticleMovingListTable lists (no particle may have
//                    been created during the sweep), and only they are updated; they become the new hint.
//  the exchange:     the hint is verified with the FirstCellParticleTable lists, and only the hint blocks of the boundary
//                    layer are searched for the particles to send; the receiving blocks are added to the hint.
//
//The restricted sweeps are used only in configurations where skipping an empty block has no side effect: MPI-only,
//no ECSIM field solver (SetBlock_E/B() are called for every block), and no execution-time load balancing (the time
//spent on every block is added to its load measure). They are tried only when the particles are few
//(NAllPart*4<=nLocalBlocks), so that in a dense run the cost is one comparison per step.

bool PIC::Mover::SparseParticleLists::Enabled=true;
unsigned long int PIC::Mover::SparseParticleLists::nSparseMoverSweeps=0,PIC::Mover::SparseParticleLists::nFullMoverSweeps=0;
unsigned long int PIC::Mover::SparseParticleLists::nSparseListUpdates=0,PIC::Mover::SparseParticleLists::nFullListUpdates=0;
unsigned long int PIC::Mover::SparseParticleLists::nSparseExchanges=0,PIC::Mover::SparseParticleLists::nFullExchanges=0;
unsigned long int PIC::Mover::SparseParticleLists::nSparseListSorts=0,PIC::Mover::SparseParticleLists::nFullListSorts=0;

namespace {
  typedef cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> cSparseNode;

  const int SparseCellNumber=_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;

  //the hint: the blocks that can hold particles; valid only for the mesh/domain decomposition it was made for
  struct cSparseHint {
    std::vector<cSparseNode*> nodes;
    bool valid=false;
    unsigned long int MeshModificationCounter=0;
  } SparseHint;

  //the position of the nodes in the lists that the full sweeps use. The maps are rebuilt when the mesh or the
  //domain decomposition changes (the mesh modification counter, BlockTable, or the heads of the node lists)
  struct cSparseNodeMaps {
    bool valid=false;     //the key below is set
    bool usable=false;    //the maps can be used (every node is in one list only)
    unsigned long int MeshModificationCounter=0;
    int LastMeshModificationID=-1;
    cSparseNode **BlockTable=NULL;
    unsigned int nLocalBlocks=0;
    std::vector<cSparseNode*> ListHeads;   //ParallelNodesDistributionList[ThisThread], DomainBoundaryLayerNodesList[0..nTotalThreads-1]

    std::unordered_map<cSparseNode*,int> BlockTableIndex;    //the index in BlockTable (the order of the mover sweep)
    //the list (thread: ParallelNodesDistributionList[ThisThread] for thread==ThisThread, DomainBoundaryLayerNodesList[thread] otherwise;
    //the lists of the update and of the exchange) and the position in it
    std::unordered_map<cSparseNode*,std::pair<int,long int> > ListPosition;
  } SparseNodeMaps;

  void SparseGetListHeads(std::vector<cSparseNode*>& heads) {
    heads.clear();
    heads.push_back(PIC::Mesh::mesh->ParallelNodesDistributionList[PIC::Mesh::mesh->ThisThread]);

    for (int thread=0;thread<PIC::Mesh::mesh->nTotalThreads;thread++) {
      heads.push_back((PIC::Mesh::mesh->DomainBoundaryLayerNodesList!=NULL) ? PIC::Mesh::mesh->DomainBoundaryLayerNodesList[thread] : NULL);
    }
  }

  //true when the maps describe the current mesh and domain decomposition (rebuild them when needed)
  bool SparseUpdateNodeMaps() {
    static std::vector<cSparseNode*> heads;

    SparseGetListHeads(heads);

    if ((SparseNodeMaps.valid==true)&&(SparseNodeMaps.MeshModificationCounter==PIC::Mesh::mesh->nMeshModificationCounter)&&
        (SparseNodeMaps.LastMeshModificationID==PIC::DomainBlockDecomposition::LastMeshModificationID)&&
        (SparseNodeMaps.BlockTable==PIC::DomainBlockDecomposition::BlockTable)&&(SparseNodeMaps.nLocalBlocks==PIC::DomainBlockDecomposition::nLocalBlocks)&&
        (SparseNodeMaps.ListHeads==heads)) return SparseNodeMaps.usable;

    SparseNodeMaps.BlockTableIndex.clear();
    SparseNodeMaps.ListPosition.clear();

    SparseNodeMaps.MeshModificationCounter=PIC::Mesh::mesh->nMeshModificationCounter;
    SparseNodeMaps.LastMeshModificationID=PIC::DomainBlockDecomposition::LastMeshModificationID;
    SparseNodeMaps.BlockTable=PIC::DomainBlockDecomposition::BlockTable;
    SparseNodeMaps.nLocalBlocks=PIC::DomainBlockDecomposition::nLocalBlocks;
    SparseNodeMaps.ListHeads=heads;
    SparseNodeMaps.valid=true;
    SparseNodeMaps.usable=false;

    for (unsigned int i=0;i<PIC::DomainBlockDecomposition::nLocalBlocks;i++) SparseNodeMaps.BlockTableIndex[PIC::DomainBlockDecomposition::BlockTable[i]]=i;

    for (int thread=0;thread<PIC::Mesh::mesh->nTotalThreads;thread++) {
      long int position=0;
      cSparseNode *node=(thread==PIC::Mesh::mesh->ThisThread) ? PIC::Mesh::mesh->ParallelNodesDistributionList[thread] :
        ((PIC::Mesh::mesh->DomainBoundaryLayerNodesList!=NULL) ? PIC::Mesh::mesh->DomainBoundaryLayerNodesList[thread] : NULL);

      for (;node!=NULL;node=node->nextNodeThisThread) {
        //a node in two lists (not expected) cannot be ordered: do not use the sparse sweeps
        if (SparseNodeMaps.ListPosition.insert(std::make_pair(node,std::make_pair(thread,position++))).second==false) {
          SparseNodeMaps.BlockTableIndex.clear();
          SparseNodeMaps.ListPosition.clear();
          return false;
        }
      }
    }

    SparseNodeMaps.usable=true;
    return true;
  }

  //the hint nodes, each once
  void SparseUniqueNodes(std::vector<cSparseNode*>& nodes) {
    std::sort(nodes.begin(),nodes.end());
    nodes.erase(std::unique(nodes.begin(),nodes.end()),nodes.end());
  }

  //the number of particles in the lists 'table' of the block; -1 if more than nMax (a corrupted list)
  template <class T> long int SparseCountListParticles(T *table,long int nMax) {
    long int count=0;

    for (int icell=0;icell<SparseCellNumber;icell++) {
      for (long int ptr=table[icell];ptr!=-1;ptr=PIC::ParticleBuffer::GetNext(ptr)) {
        if (++count>nMax) return -1;
      }
    }

    return count;
  }

  //true when the hint is usable: made for the current mesh and decomposition, and the maps are current
  bool SparseHintIsCurrent() {
    if ((PIC::Mover::SparseParticleLists::Applicable()==false)||(SparseHint.valid==false)) return false;
    if (SparseHint.MeshModificationCounter!=PIC::Mesh::mesh->nMeshModificationCounter) return false;

    return SparseUpdateNodeMaps();
  }

  //verify that the FirstCellParticleTable lists of the hint blocks hold all NAllPart particles
  bool SparseVerifyHintFirstLists() {
    if (SparseHintIsCurrent()==false) return false;

    SparseUniqueNodes(SparseHint.nodes);

    long int count=0;

    for (auto node : SparseHint.nodes) {
      //a hint node must be in one of the lists of the full sweeps and have a block
      if ((SparseNodeMaps.ListPosition.find(node)==SparseNodeMaps.ListPosition.end())||(node->block==NULL)) return false;

      long int n=SparseCountListParticles(node->block->FirstCellParticleTable,PIC::ParticleBuffer::NAllPart-count);
      if (n<0) return false;
      count+=n;
    }

    return (count==PIC::ParticleBuffer::NAllPart);
  }
}

namespace {
  //the mover sweep: the hint blocks of BlockTable in the BlockTable order, when all particles are verified to be in
  //the FirstCellParticleTable lists of the hint blocks
  bool SparseGetVerifiedSweepNodes(std::vector<cSparseNode*>& sweep) {
    sweep.clear();
    if (SparseVerifyHintFirstLists()==false) return false;

    for (auto node : SparseHint.nodes) {
      auto it=SparseNodeMaps.BlockTableIndex.find(node);
      if (it!=SparseNodeMaps.BlockTableIndex.end()) sweep.push_back(node);
    }

    std::sort(sweep.begin(),sweep.end(),[] (cSparseNode* a,cSparseNode* b) {
      return SparseNodeMaps.BlockTableIndex.find(a)->second<SparseNodeMaps.BlockTableIndex.find(b)->second;
    });

    return true;
  }

  int SparseGetBlockTableIndex(cSparseNode* node) {
    return SparseNodeMaps.BlockTableIndex.find(node)->second;   //node is in BlockTable (SparseGetVerifiedSweepNodes())
  }

  //the list update: no particle was created during the sweep, and the tempParticleMovingListTable lists of the
  //collected blocks hold all NAllPart particles
  bool SparseVerifyMovedToNodes(std::vector<cSparseNode*>& nodes,unsigned long int AllocationCounter) {
#if _COMPILATION_MODE_ != _COMPILATION_MODE__MPI_
    return false;   //tempParticleMovingListTable exists only in the MPI mode
#else
    if (PIC::ParticleBuffer::nParticleAllocationCounter!=AllocationCounter) return false;
    if (SparseUpdateNodeMaps()==false) return false;

    SparseUniqueNodes(nodes);

    long int count=0;

    for (auto node : nodes) {
      if ((SparseNodeMaps.ListPosition.find(node)==SparseNodeMaps.ListPosition.end())||(node->block==NULL)) return false;

      long int n=SparseCountListParticles(node->block->tempParticleMovingListTable,PIC::ParticleBuffer::NAllPart-count);
      if (n<0) return false;
      count+=n;
    }

    return (count==PIC::ParticleBuffer::NAllPart);
#endif
  }

  void SparseSetHint(const std::vector<cSparseNode*>& nodes) {
    SparseHint.nodes=nodes;
    SparseHint.MeshModificationCounter=PIC::Mesh::mesh->nMeshModificationCounter;
    SparseHint.valid=true;
  }

  void SparseInvalidateHint() {
    SparseHint.nodes.clear();
    SparseHint.valid=false;
  }
}

bool PIC::Mover::SparseParticleLists::Applicable() {
  if ((_COMPILATION_MODE_!=_COMPILATION_MODE__MPI_)||(_CUDA_MODE_==_ON_)) return false;
  if (_PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_) return false;
  if (_PIC_DYNAMIC_LOAD_BALANCING_MODE_==_PIC_DYNAMIC_LOAD_BALANCING_EXECUTION_TIME_) return false;
  if (Enabled==false) return false;

  //the environment variable AMPS_SPARSE_PARTICLE_LISTS=off switches the sparse sweeps off (e.g. to compare the run time)
  static const bool DisabledByEnvironment=[] () {
    const char *v=getenv("AMPS_SPARSE_PARTICLE_LISTS");
    return (v!=NULL)&&((strcmp(v,"off")==0)||(strcmp(v,"OFF")==0)||(strcmp(v,"0")==0));
  }();

  if (DisabledByEnvironment==true) return false;

  return (PIC::ParticleBuffer::NAllPart*4<=(long int)PIC::DomainBlockDecomposition::nLocalBlocks);
}

void PIC::Mover::SparseParticleLists::AddHintNode(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node) {
  if (SparseHint.valid==true) SparseHint.nodes.push_back(node);
}

bool PIC::Mover::SparseParticleLists::VerifyHintForExchange() {
  bool res=SparseVerifyHintFirstLists();

  if (res==true) nSparseExchanges++;
  else nFullExchanges++;

  return res;
}

bool PIC::Mover::SparseParticleLists::GetVerifiedLocalHintNodes(std::vector<cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>*>& nodes) {
  bool res=SparseGetVerifiedSweepNodes(nodes);

  if (res==true) nSparseListSorts++;
  else nFullListSorts++;

  return res;
}

void PIC::Mover::SparseParticleLists::GetHintBoundaryLayerNodes(int To,std::vector<cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>*>& nodes) {
  nodes.clear();

  //the hint nodes are in the lists (verified by VerifyHintForExchange()): sort them by the position in the list of 'To'
  std::vector<std::pair<long int,cSparseNode*> > list;

  for (auto node : SparseHint.nodes) {
    auto it=SparseNodeMaps.ListPosition.find(node);

    if ((it!=SparseNodeMaps.ListPosition.end())&&(it->second.first==To)) list.push_back(std::make_pair(it->second.second,node));
  }

  std::sort(list.begin(),list.end());
  for (auto& el : list) nodes.push_back(el.second);
}

//_PIC_TEMP_PARTICLE_LIST_MODE__SHARED_ (hybrid build): the lists of the particles that a thread moves into a block it
//does not own during the parallel particle mover (see SharedTempListEpoch in pic.h). One table per thread: a thread
//changes only its own table in the parallel region; MoveParticles() reads them after the region.
unsigned long int PIC::Mesh::cDataBlockAMR_static_data::SharedTempListEpoch=0;

#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
namespace {
  struct cSharedModeForeignListKey {
    PIC::Mesh::cDataBlockAMR* block;
    int nCell;

    bool operator == (const cSharedModeForeignListKey& t) const {return (block==t.block)&&(nCell==t.nCell);}
  };

  struct cSharedModeForeignListKeyHash {
    size_t operator () (const cSharedModeForeignListKey& t) const {
      return std::hash<const void*>()(t.block)^((size_t)t.nCell*0x9e3779b97f4a7c15ULL);
    }
  };

  typedef std::unordered_map<cSharedModeForeignListKey,PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable,cSharedModeForeignListKeyHash> cSharedModeForeignListTable;

  std::vector<cSharedModeForeignListTable> SharedModeForeignListTable;
}

PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable* PIC::Mesh::cDataBlockAMR::GetSharedModeForeignList(int thread,cDataBlockAMR* block,int nCell,bool create) {
  if ((thread<0)||(thread>=(int)SharedModeForeignListTable.size())) {
    if (create==false) return NULL;
    ::exit(__LINE__,__FILE__,"Error: the thread's list table is not allocated (more OpenMP threads than in ClearSharedModeForeignLists())");
  }

  cSharedModeForeignListTable& table=SharedModeForeignListTable[thread];
  cSharedModeForeignListKey key={block,nCell};

  if (create==false) {
    if (table.empty()==true) return NULL;

    auto it=table.find(key);
    return (it==table.end()) ? NULL : &(it->second);
  }

  cTempParticleMovingListMultiThreadTable empty;

  empty.first=-1,empty.last=-1;
  return &(table.emplace(key,empty).first->second);
}

void PIC::Mesh::cDataBlockAMR::ClearSharedModeForeignLists(int nThreads) {
  //a list that MoveParticles() did not link (its block was not among the blocks whose lists it updates) goes into the
  //block's shared list, where the particle would have been before (in the thread order)
  for (auto& table : SharedModeForeignListTable) for (auto& t : table) if (t.second.last!=-1) {
    cTempParticleMovingListMultiThreadTable* shared=t.first.block->GetSharedTempParticleMovingList(t.first.nCell);

    PIC::ParticleBuffer::SetNext(shared->first,t.second.last);
    if (shared->first!=-1) PIC::ParticleBuffer::SetPrev(t.second.last,shared->first);
    else shared->last=t.second.last;

    shared->first=t.second.first;
  }

  for (auto& table : SharedModeForeignListTable) table.clear();
  if ((int)SharedModeForeignListTable.size()<nThreads) SharedModeForeignListTable.resize(nThreads);
}
#endif

void PIC::Mover::MoveParticles() {
  int s,i,j,k;
  long int ParticleList,ptr;
  double LocalTimeStep;

  if (_PIC_MOVER_INTEGRATOR_MODE_ == _PIC_MOVER_INTEGRATOR_MODE__OFF_) {
    return;
  }

  if (UserDefinedMoverManager!=NULL) {
    UserDefinedMoverManager();
    return;
  }

  //the total number of the particle moving procedure calls
  static unsigned long int nTotalCalls=0;
  nTotalCalls++;

  //in case when particles are 1) traced along filed lines, and 2) particle lists are attached to the 
  //field line segments -> call particle mover procedure from PIC::Mover::FieldLine
  if ((_PIC_PARTICLE_LIST_ATTACHING_==_PIC_PARTICLE_LIST_ATTACHING_FL_SEGMENT_)&&(_PIC_FIELD_LINE_MODE_==_PIC_MODE_ON_)) {
    FieldLine::MoveParticles();
    return;
  } 

  //launch multi-threaded Lapenta particle mover
#if _CUDA_MODE_ == _ON_
  LapentaMultiThreadedMoverGPU();
  return;
#endif


  if (_PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_) {
#if _PIC_MOVER__MPI_MULTITHREAD_ == _PIC_MODE_ON_
#if _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_

    int this_thread_id;
    int thread_id_table_size=4;

    std::thread tTable[_PIC_NUMBER_STD_THREADS_];

    for (int i=1;i<_PIC_NUMBER_STD_THREADS_;i++) {
      tTable[i]=std::thread(LapentaMultiThreadedMover,i,_PIC_NUMBER_STD_THREADS_);
    }

    LapentaMultiThreadedMover(0,_PIC_NUMBER_STD_THREADS_);

    for (int i=1;i<_PIC_NUMBER_STD_THREADS_;i++)  tTable[i].join();

    return;
#endif
#endif
  }


  //the table of increments for accessing the cells in the block
  static bool initTableFlag=false;
  static int centerNodeIndexTable_Glabal[_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_];
  static int nTotalCenterNodes=-1;

  if (initTableFlag==false) {
    nTotalCenterNodes=0,initTableFlag=true;

    switch (DIM) {
    case 3:
      for (k=0;k<_BLOCK_CELLS_Z_;k++) for (j=0;j<_BLOCK_CELLS_Y_;j++) for (i=0;i<_BLOCK_CELLS_X_;i++) {
        centerNodeIndexTable_Glabal[nTotalCenterNodes++]=PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k);
      }

      break;
    case 2:
      for (j=0;j<_BLOCK_CELLS_Y_;j++) for (i=0;i<_BLOCK_CELLS_X_;i++) {
        centerNodeIndexTable_Glabal[nTotalCenterNodes++]=PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k);
      }

      break;
    case  1:
      for (i=0;i<_BLOCK_CELLS_X_;i++) {
        centerNodeIndexTable_Glabal[nTotalCenterNodes++]=PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k);
      }
    }
  }

  int centerNodeIndexTable[_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_];

  memcpy(centerNodeIndexTable,centerNodeIndexTable_Glabal,_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_*sizeof(int));

  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::Mesh::mesh->ParallelNodesDistributionList[PIC::Mesh::mesh->ThisThread];
  PIC::Mesh::cDataBlockAMR *block;

  long int FirstCellParticleTable[_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_];


  if  (_PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_) {
    if (!PIC::Mover::E_Corner){
      PIC::Mover::E_Corner=new double * [nTotalThreadsOpenMP];
      PIC::Mover::E_Corner[0]=new double [nTotalThreadsOpenMP*(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1)*3];
      for (int ii=1; ii<nTotalThreadsOpenMP; ii++)  
        PIC::Mover::E_Corner[ii] = PIC::Mover::E_Corner[ii-1]+(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1)*3;
    } 

    if (!PIC::Mover::lastNode_E_corner) {
      PIC::Mover::lastNode_E_corner = new cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> * [nTotalThreadsOpenMP]; 
    }

    switch (_PIC_FIELD_SOLVER_B_MODE_) {
    case _PIC_FIELD_SOLVER_B_CORNER_BASED_:
      if (!PIC::Mover::B_Corner) {
        PIC::Mover::B_Corner=new double * [nTotalThreadsOpenMP];
        PIC::Mover::B_Corner[0]=new double [nTotalThreadsOpenMP*(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1)*3];
        for (int ii=1; ii<nTotalThreadsOpenMP; ii++)
          PIC::Mover::B_Corner[ii] = PIC::Mover::B_Corner[ii-1]+(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1)*3;
      }

      if (!PIC::Mover::lastNode_B_corner) {
        PIC::Mover::lastNode_B_corner = new cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> * [nTotalThreadsOpenMP];
      }
      break;

    case _PIC_FIELD_SOLVER_B_CENTER_BASED_:
      if (!PIC::Mover::B_Center) {
        PIC::Mover::B_Center=new double * [nTotalThreadsOpenMP];
        PIC::Mover::B_Center[0]=new double [nTotalThreadsOpenMP*(_TOTAL_BLOCK_CELLS_X_)*(_TOTAL_BLOCK_CELLS_Y_)*(_TOTAL_BLOCK_CELLS_Z_)*3];
        for (int ii=1; ii<nTotalThreadsOpenMP; ii++)
          PIC::Mover::B_Center[ii] = PIC::Mover::B_Center[ii-1]+(_TOTAL_BLOCK_CELLS_X_)*(_TOTAL_BLOCK_CELLS_Y_)*(_TOTAL_BLOCK_CELLS_Z_)*3;
      }

      if (!PIC::Mover::lastNode_B_center) {
        PIC::Mover::lastNode_B_center = new cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> * [nTotalThreadsOpenMP];
      }
    }
  }


  //move existing particles
  //The OpenMP variants below give each thread one contiguous range of the work items (blocks or cells of BlockTable),
  //in the thread order, balanced by the number of particles (PIC::OpenMP::ContiguousPartition()); each thread moves
  //its range in increasing order. update_openmp() links the per-thread lists of a cell in the thread order, so every
  //cell list gets the order of the MPI-only mover (the reverse of the order in which the particles were moved), for
  //any number of threads. With schedule(dynamic,1) the order of a cell's particles depended on which thread had
  //moved which block, i.e. on the thread timing, and so did the sums over them (J and the mass matrix of ECSIM, the
  //sampled moments): two runs of the same executable differed in the last digits.
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  //the number of particles in a cell of BlockTable
  auto CountCellParticles = [] (PIC::Mesh::cDataBlockAMR *block,int nCell) {
    long int n=0;

    for (long int p=block->FirstCellParticleTable[nCell];p!=-1;p=PIC::ParticleBuffer::GetNext(p)) n++;
    return n;
  };

  //_PIC_TEMP_PARTICLE_LIST_MODE__SHARED_: the owner of each block of BlockTable in this call (see SharedTempListEpoch
  //in pic.h); the blocks that are not in BlockTable (the boundary layer of the other processes) have no owner
  static unsigned long int SharedTempListCallCounter=0;

  auto SetSharedTempListOwners = [&] (int nThreads,const std::function<int(int)>& BlockOwner) {
    if (_PIC_TEMP_PARTICLE_LIST_MODE_!=_PIC_TEMP_PARTICLE_LIST_MODE__SHARED_) return;

    PIC::Mesh::cDataBlockAMR::ClearSharedModeForeignLists(nThreads);
    if (++SharedTempListCallCounter==0) SharedTempListCallCounter=1;

    for (int nLocalNode=0;nLocalNode<DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      PIC::Mesh::cDataBlockAMR *block=DomainBlockDecomposition::BlockTable[nLocalNode]->block;

      if (block==NULL) continue;
      block->TempListOwnerThread=BlockOwner(nLocalNode);
      block->TempListOwnerEpoch=SharedTempListCallCounter;
    }

    PIC::Mesh::cDataBlockAMR_static_data::SharedTempListEpoch=SharedTempListCallCounter;
  };
#endif

  //**************************  OpenMP + MPI + block's splitting *********************************
  auto mpi_openmp__split_blocks =[&] () {
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
    const int nLocalBlocks=DomainBlockDecomposition::nLocalBlocks;
    std::vector<long int> BlockWeight(nLocalBlocks,0);
    std::vector<int> ThreadBegin;

#pragma omp parallel default(shared)
    {
      //the weight of a block: its particles (+1)
#pragma omp for schedule(static)
      for (int nLocalNode=0;nLocalNode<nLocalBlocks;nLocalNode++) {
        PIC::Mesh::cDataBlockAMR *block=DomainBlockDecomposition::BlockTable[nLocalNode]->block;
        long int n=1;

        if (block!=NULL) for (int nCell=0;nCell<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;nCell++) n+=CountCellParticles(block,nCell);
        BlockWeight[nLocalNode]=n;
      }

#pragma omp single
      {
        PIC::OpenMP::ContiguousPartition(BlockWeight,omp_get_num_threads(),ThreadBegin);

        SetSharedTempListOwners(omp_get_num_threads(),[&] (int nLocalNode) {
          return (int)(std::upper_bound(ThreadBegin.begin(),ThreadBegin.end(),nLocalNode)-ThreadBegin.begin())-1;
        });
      } //the implicit barrier: the partition is known to all threads

      const int this_thread=omp_get_thread_num();

      for (int nLocalNode=ThreadBegin[this_thread];nLocalNode<ThreadBegin[this_thread+1];nLocalNode++) {
        cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=DomainBlockDecomposition::BlockTable[nLocalNode];

        PIC::Mesh::cDataBlockAMR *block;
        int i,j,k,s;
        long int *FirstCellParticleTable;
        long int ParticleList,ptr;
        double LocalTimeStep;
        double StartTime;

        if (_PIC_DYNAMIC_LOAD_BALANCING_MODE_ == _PIC_DYNAMIC_LOAD_BALANCING_EXECUTION_TIME_) {
          StartTime=MPI_Wtime();
        }

        if ((block=node->block)==NULL) continue;

        FirstCellParticleTable=block->FirstCellParticleTable;

        if  (_PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_) {
          PIC::Mover::SetBlock_E(node);
          PIC::Mover::SetBlock_B(node);
        }

        long int nMovedParticles=0;

        for (k=0;k<_BLOCK_CELLS_Z_;k++) {
          for (j=0;j<_BLOCK_CELLS_Y_;j++) {
            for (i=0;i<_BLOCK_CELLS_X_;i++) {
              ParticleList=FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];

              PIC::FieldSolver::Electromagnetic::ECSIM::GCFieldStencilCache cellStencilCache;
              while (ParticleList!=-1) {
                ptr=ParticleList;
                ParticleList=PIC::ParticleBuffer::GetNext(ParticleList);
                s=PIC::ParticleBuffer::GetI(ptr);
                LocalTimeStep=block->GetLocalTimeStep(s);
                PIC::Mover::DispatchParticleMover(ptr,LocalTimeStep,node,&cellStencilCache);
                nMovedParticles++;
              }

            }
          }
        }

        if (_PIC_DYNAMIC_LOAD_BALANCING_MODE_ == _PIC_DYNAMIC_LOAD_BALANCING_EXECUTION_TIME_) {
          node->ParallelLoadMeasure+=MPI_Wtime()-StartTime;
        }

        //load balancing by the particle number: count the moved particles as the MPI-only mover (mpi_move_block()) does;
        //without it the hybrid build balanced the load with a measure that the mover never set, and its domain
        //decomposition after the first rebalancing differed from that of the MPI-only build
        if (_PIC_DYNAMIC_LOAD_BALANCING_MODE_==_PIC_DYNAMIC_LOAD_BALANCING_PARTICLE_NUMBER_) {
          node->ParallelLoadMeasure+=nMovedParticles;
        }
      }
    }
#endif
  };

  //**************************  OpenMP + MPI + cell's splitting *********************************
  auto mpi_openmp__split_cells = [&] () {
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
    //reset the balancing counters
    for (int nLocalNode=0;nLocalNode<DomainBlockDecomposition::nLocalBlocks;nLocalNode++) for (int thread=0;thread<PIC::nTotalThreadsOpenMP;thread++) {
      node=DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block!=NULL) {*(thread+(double*)(node->block->GetAssociatedDataBufferPointer()+PIC::Mesh::cDataBlockAMR_static_data::LoadBalancingMeasureOffset))=0.0;
      }
    }

    int LoadBalancingMeasureOffset=PIC::Mesh::cDataBlockAMR_static_data::LoadBalancingMeasureOffset;
    const int nBlockCells=_BLOCK_CELLS_Z_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_X_;
    const int nTotalCells=DomainBlockDecomposition::nLocalBlocks*nBlockCells;
    std::vector<long int> CellWeight(nTotalCells,0);
    std::vector<int> ThreadBegin;

    //loop through all particles
#pragma omp parallel default(shared)
    {
      //the weight of a cell: its particles (+1)
#pragma omp for schedule(static)
      for (int cnt=0;cnt<nTotalCells;cnt++) {
        PIC::Mesh::cDataBlockAMR *block=DomainBlockDecomposition::BlockTable[cnt/nBlockCells]->block;

        CellWeight[cnt]=1+((block!=NULL) ? CountCellParticles(block,cnt%nBlockCells) : 0);
      }

#pragma omp single
      {
        PIC::OpenMP::ContiguousPartition(CellWeight,omp_get_num_threads(),ThreadBegin);

        //the owner of a block: the thread that moves the particles of its first cell
        SetSharedTempListOwners(omp_get_num_threads(),[&] (int nLocalNode) {
          return (int)(std::upper_bound(ThreadBegin.begin(),ThreadBegin.end(),nLocalNode*nBlockCells)-ThreadBegin.begin())-1;
        });
      } //the implicit barrier: the partition is known to all threads

      const int this_thread=omp_get_thread_num();
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *last_node=NULL;
      int i,j,k,s;
      long int ParticleList,ptr;
      double LocalTimeStep;

      for (int cnt=ThreadBegin[this_thread];cnt<ThreadBegin[this_thread+1];cnt++) {
        int nLocalNode,ii=cnt;
        double StartTime;

        cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node;
        PIC::Mesh::cDataBlockAMR *block;

        nLocalNode=ii/(_BLOCK_CELLS_Z_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_X_);
        node=DomainBlockDecomposition::BlockTable[nLocalNode];

        if ((block=node->block)==NULL) continue;

        if (last_node!=node && _PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_) {
          PIC::Mover::SetBlock_E(node);
          PIC::Mover::SetBlock_B(node);

          last_node=node;
        }


        ii-=nLocalNode*_BLOCK_CELLS_Z_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_X_;

        k=ii/(_BLOCK_CELLS_Y_*_BLOCK_CELLS_X_);
        ii-=k*_BLOCK_CELLS_Y_*_BLOCK_CELLS_X_;

        j=ii/_BLOCK_CELLS_X_;
        ii-=j*_BLOCK_CELLS_X_;

        i=ii;

        if (_PIC_DYNAMIC_LOAD_BALANCING_MODE_ == _PIC_DYNAMIC_LOAD_BALANCING_EXECUTION_TIME_) StartTime=MPI_Wtime();

        ParticleList=block->FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];
        long int nMovedParticles=0;

        PIC::FieldSolver::Electromagnetic::ECSIM::GCFieldStencilCache cellStencilCache;
        while (ParticleList!=-1) {
          ptr=ParticleList;
          ParticleList=PIC::ParticleBuffer::GetNext(ParticleList);
          s=PIC::ParticleBuffer::GetI(ptr);
          LocalTimeStep=block->GetLocalTimeStep(s);

          PIC::Mover::DispatchParticleMover(ptr,LocalTimeStep,node,&cellStencilCache);
          nMovedParticles++;
        }

        if (_PIC_DYNAMIC_LOAD_BALANCING_MODE_ == _PIC_DYNAMIC_LOAD_BALANCING_EXECUTION_TIME_) {
          *(this_thread+(double*)(block->GetAssociatedDataBufferPointer()+LoadBalancingMeasureOffset))+=MPI_Wtime()-StartTime;
        }

        //load balancing by the particle number: as in the MPI-only mover (the per-thread slots are summed below;
        //the counts are integers, so the sum does not depend on the order)
        if (_PIC_DYNAMIC_LOAD_BALANCING_MODE_==_PIC_DYNAMIC_LOAD_BALANCING_PARTICLE_NUMBER_) {
          *(this_thread+(double*)(block->GetAssociatedDataBufferPointer()+LoadBalancingMeasureOffset))+=nMovedParticles;
        }
      }
    }

    //sum-up the balancing measure
    for (int nLocalNode=0;nLocalNode<DomainBlockDecomposition::nLocalBlocks;nLocalNode++) for (int thread=0;thread<PIC::nTotalThreadsOpenMP;thread++) {
      node=DomainBlockDecomposition::BlockTable[nLocalNode];
      node->ParallelLoadMeasure+=*(thread+(double*)(node->block->GetAssociatedDataBufferPointer()+PIC::Mesh::cDataBlockAMR_static_data::LoadBalancingMeasureOffset));
    }
#endif
  };

  //**************************  OpenMP + MPI + particle's splitting *********************************
  auto mpi_openmp__split_particles = [&] () {
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node;
    PIC::Mesh::cDataBlockAMR *block;
    int i,j,k,s;
    long int FirstCellParticleTable[_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_];
    long int ParticleList,ptr;
    double LocalTimeStep;

#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
    //every thread moves a part of every cell list (thread t: the t-th part in the list order, deterministic): thread 0
    //uses the shared lists, the others their own (_PIC_TEMP_PARTICLE_LIST_MODE__SHARED_ only)
    SetSharedTempListOwners(PIC::nTotalThreadsOpenMP,[] (int nLocalNode) {return 0;});
#endif

    for (int nLocalNode=0;nLocalNode<DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      node=DomainBlockDecomposition::BlockTable[nLocalNode];

      if ((block=node->block)==NULL) continue;

      memcpy(FirstCellParticleTable,block->FirstCellParticleTable,_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_*sizeof(long int));

      for (k=0;k<_BLOCK_CELLS_Z_;k++) {
        for (j=0;j<_BLOCK_CELLS_Y_;j++) {
          for (i=0;i<_BLOCK_CELLS_X_;i++) {

            int ptr_temp=FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];
            int nTotalParticles=0;

            while (ptr_temp!=-1){ 
              nTotalParticles++;
              ptr_temp=PIC::ParticleBuffer::GetNext(ptr_temp);
            }

            int nParticlePerThread=nTotalParticles/PIC::nTotalThreadsOpenMP; 
            ParticleList=FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];

#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
#pragma omp parallel  shared(DomainBlockDecomposition::BlockTable,DomainBlockDecomposition::nLocalBlocks,PIC::Mesh::mesh) \
    firstprivate (nParticlePerThread,node,LocalTimeStep,ParticleList) private(ptr,s)
#endif
            {
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
              int thread=omp_get_thread_num(); 
#else 
              int thread=0;
#endif

              int nParticleSkip=thread*nParticlePerThread;

              for (int ii=0;ii<nParticleSkip;ii++) {
                ParticleList=PIC::ParticleBuffer::GetNext(ParticleList);
              } 

#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
#pragma omp barrier
#endif

              if (thread==PIC::nTotalThreadsOpenMP-1) {
                nParticlePerThread=nTotalParticles;
              }

              PIC::FieldSolver::Electromagnetic::ECSIM::GCFieldStencilCache cellStencilCache;
              for (int ii=0;(ii<nParticlePerThread)&&(ParticleList!=-1);ii++) {
                ptr=ParticleList;
                if (ptr==-1) break;

                ParticleList=PIC::ParticleBuffer::GetNext(ParticleList);

                s=PIC::ParticleBuffer::GetI(ptr);
                LocalTimeStep=block->GetLocalTimeStep(s);

                if  (_PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_) {
                  PIC::Mover::SetBlock_E(node);
                  PIC::Mover::SetBlock_B(node);
                }

                PIC::Mover::DispatchParticleMover(ptr,LocalTimeStep,node,&cellStencilCache);
              }
            }

            //load balancing by the particle number: as in the MPI-only mover
            if (_PIC_DYNAMIC_LOAD_BALANCING_MODE_==_PIC_DYNAMIC_LOAD_BALANCING_PARTICLE_NUMBER_) {
              node->ParallelLoadMeasure+=nTotalParticles;
            }
          }
        }
      }
    } 
  };



  //************************** MPI ONLY  *********************************
  //sparse sweep of the particle lists (SparseParticleLists): the blocks that hold the moved particles are collected
  //while SparseCollect==true; the collection stops when a particle is created during the sweep
  std::vector<cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>*> SparseMovedToNodes;
  bool SparseCollect=false,SparseAttempted=false;
  const unsigned long int SparseAllocationCounter=PIC::ParticleBuffer::nParticleAllocationCounter;

  //move the particles of one block
  auto mpi_move_block = [&] (cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
      PIC::Mesh::cDataBlockAMR *block=node->block;
      double StartTime;

      if (!block) return;

      if  (_PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_) {
        PIC::Mover::SetBlock_E(node);
        PIC::Mover::SetBlock_B(node);
      }

      if (_PIC_DYNAMIC_LOAD_BALANCING_MODE_ == _PIC_DYNAMIC_LOAD_BALANCING_EXECUTION_TIME_) {
        StartTime=MPI_Wtime();
      }

      //block=node->block;
      long int *FirstCellParticleTable=block->FirstCellParticleTable; 
      int imax=_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;

      for (i=0;i<imax;i++,FirstCellParticleTable++) {
        PIC::FieldSolver::Electromagnetic::ECSIM::GCFieldStencilCache cellStencilCache;
        while (*FirstCellParticleTable!=-1) {
          ptr=*FirstCellParticleTable;
          *FirstCellParticleTable=PIC::ParticleBuffer::GetNext(ptr);
          s=PIC::ParticleBuffer::GetI(ptr);
          LocalTimeStep=block->GetLocalTimeStep(s);

          PIC::Mover::DispatchParticleMover(ptr,LocalTimeStep,node,&cellStencilCache);

          //the block that holds the moved particle: the block of its new location
          if (SparseCollect==true) {
            if (PIC::ParticleBuffer::nParticleAllocationCounter!=SparseAllocationCounter) SparseCollect=false;
            else if (PIC::ParticleBuffer::IsParticleAllocated(ptr)==true) {
              cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *MovedToNode=PIC::Mesh::mesh->findTreeNode(PIC::ParticleBuffer::GetX(ptr),node);

              if (MovedToNode!=NULL) SparseMovedToNodes.push_back(MovedToNode);
              else SparseCollect=false;
            }
          }

          if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) {
            nTotalCalls++;
          }

          //if dynamics load balancing is done according to the particle number -> count particle in the particle mover (in case that the sampling procedure is disabled)  
          if (_PIC_DYNAMIC_LOAD_BALANCING_MODE_==_PIC_DYNAMIC_LOAD_BALANCING_PARTICLE_NUMBER_) {
            node->ParallelLoadMeasure++;
          } 
        }
      }

      if (_PIC_DYNAMIC_LOAD_BALANCING_MODE_ == _PIC_DYNAMIC_LOAD_BALANCING_EXECUTION_TIME_) {
        node->ParallelLoadMeasure+=MPI_Wtime()-StartTime;
      }
  };

  //the full sweep: all blocks of BlockTable
  auto mpi_only = [&] () {
    for (int nLocalNode=0;nLocalNode<DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      mpi_move_block(DomainBlockDecomposition::BlockTable[nLocalNode]);
    }
  };

  //the sparse sweep: only the hint blocks (in the BlockTable order) when all particles are verified to be in them,
  //the full sweep otherwise. The blocks that hold the moved particles are collected in both cases.
  auto mpi_sparse = [&] () {
    std::vector<cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>*> SweepNodes;

    SparseCollect=true,SparseAttempted=true;

    if (SparseGetVerifiedSweepNodes(SweepNodes)==false) {
      SparseParticleLists::nFullMoverSweeps++;
      mpi_only();
      return;
    }

    SparseParticleLists::nSparseMoverSweeps++;

    for (auto node : SweepNodes) {
      mpi_move_block(node);

      if (PIC::ParticleBuffer::nParticleAllocationCounter!=SparseAllocationCounter) {
        //a particle was created (it can be in a list of any block): continue as the full sweep from the next block of BlockTable
        for (int nLocalNode=SparseGetBlockTableIndex(node)+1;nLocalNode<DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
          mpi_move_block(DomainBlockDecomposition::BlockTable[nLocalNode]);
        }

        SparseCollect=false;
        return;
      }
    }
  };


  auto update_mpi = [&] (cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
    PIC::Mesh::cDataBlockAMR *block;

    block=node->block;
    if (!block) return;

#if _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
    memcpy(block->FirstCellParticleTable,block->tempParticleMovingListTable,_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_*sizeof(long int));
    memcpy(block->tempParticleMovingListTable,FirstCellParticleTable,_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_*sizeof(long int));
#endif
  };

  auto update_openmp =[&] (cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
    int thread_OpenMP;

    PIC::Mesh::cDataBlockAMR *block;

    block=node->block;
    if (!block) return;

#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
    memcpy(block->FirstCellParticleTable,FirstCellParticleTable,_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_*sizeof(long int));

    //link the lists created by each OpenMP threads
    long int FirstParticle,LastParticle=-1;
    PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable* ThreadTempParticleMovingData;

    if ((_PIC_TEMP_PARTICLE_LIST_MODE_==_PIC_TEMP_PARTICLE_LIST_MODE__SHARED_)&&(PIC::Mesh::cDataBlockAMR_static_data::SharedTempListEpoch!=0)) {
      //the shared list of a block holds the particles that its owner moved into it, the other threads' particles are
      //in their own lists (see SetSharedTempListOwners()): link them in the thread order as in the unique-list mode
      //below. A block that has no owner (e.g. of another process) gets only the threads' own lists in this call; its
      //shared list, which is empty then, is linked first.
      const int owner=(block->TempListOwnerEpoch==PIC::Mesh::cDataBlockAMR_static_data::SharedTempListEpoch) ? block->TempListOwnerThread : -1;

      for (int nCell=0;nCell<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;nCell++) {
        long int *FirstCellParticlePtr=block->FirstCellParticleTable+nCell;

        auto link = [&] (PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable* list) {
          if (list==NULL) return;

          if (list->last!=-1) {
            PIC::ParticleBuffer::SetNext(*FirstCellParticlePtr,list->last);
            if (*FirstCellParticlePtr!=-1) PIC::ParticleBuffer::SetPrev(list->last,*FirstCellParticlePtr);

            *FirstCellParticlePtr=list->first;
          }

          list->first=-1;
          list->last=-1;
        };

        if (owner==-1) link(block->GetSharedTempParticleMovingList(nCell));

        for (thread_OpenMP=0;thread_OpenMP<PIC::nTotalThreadsOpenMP;thread_OpenMP++) {
          link((thread_OpenMP==owner) ? block->GetSharedTempParticleMovingList(nCell) :
            PIC::Mesh::cDataBlockAMR::GetSharedModeForeignList(thread_OpenMP,block,nCell,false));
        }
      }

      return;
    }

    for (thread_OpenMP=0;thread_OpenMP<PIC::nTotalThreadsOpenMP;thread_OpenMP++) {
      for (k=0;k<_BLOCK_CELLS_Z_;k++) for (j=0;j<_BLOCK_CELLS_Y_;j++) for (i=0;i<_BLOCK_CELLS_X_;i++) {
        ThreadTempParticleMovingData=block->GetTempParticleMovingListMultiThreadTable(thread_OpenMP,i,j,k);
        LastParticle=ThreadTempParticleMovingData->last;

        if (LastParticle!=-1) {
          FirstParticle=ThreadTempParticleMovingData->first;

          //link patricle list
          long int *FirstCellParticlePtr=block->FirstCellParticleTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k);

          PIC::ParticleBuffer::SetNext(*FirstCellParticlePtr,LastParticle);
          if (*FirstCellParticlePtr!=-1) PIC::ParticleBuffer::SetPrev(LastParticle,*FirstCellParticlePtr);

          *FirstCellParticlePtr=FirstParticle;
        }

        ThreadTempParticleMovingData->first=-1;
        ThreadTempParticleMovingData->last=-1;
      }
    }
#endif
  };




  //move particles
  switch (_COMPILATION_MODE_) {
  case  _COMPILATION_MODE__MPI_:
    if (SparseParticleLists::Applicable()==true) mpi_sparse();
    else mpi_only();
    break;
  case _COMPILATION_MODE__HYBRID_:
    switch (_PIC__OPENMP_THREAD_SPLIT_MODE_) {
    case _PIC__OPENMP_THREAD_SPLIT_MODE__BLOCKS_:
      mpi_openmp__split_blocks();
      break;

    case _PIC__OPENMP_THREAD_SPLIT_MODE__CELLS_:
      mpi_openmp__split_cells();
      break;

    case _PIC__OPENMP_THREAD_SPLIT_MODE__PARTICLES_:
      mpi_openmp__split_particles();
    }
  }

  //update the particle lists (The connecting and local processors)
  for (k=0;k<_BLOCK_CELLS_Z_;k++) {
    for (j=0;j<_BLOCK_CELLS_Y_;j++) {
      for (i=0;i<_BLOCK_CELLS_X_;i++) {

        //LocalCellNumber=PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k);

        FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)]=-1;
      }
    }
  }

  //sparse update: only the blocks that hold the moved particles, when they are verified to hold all particles
  //(the update of any other block would copy an empty list over an empty list)
  if ((_COMPILATION_MODE_==_COMPILATION_MODE__MPI_)&&(SparseCollect==true)&&(SparseVerifyMovedToNodes(SparseMovedToNodes,SparseAllocationCounter)==true)) {
    for (auto node : SparseMovedToNodes) update_mpi(node);

    SparseSetHint(SparseMovedToNodes);
    SparseParticleLists::nSparseListUpdates++;
    return;
  }

  SparseInvalidateHint();
  if (SparseAttempted==true) SparseParticleLists::nFullListUpdates++;

  for (int thread=0;thread<PIC::Mesh::mesh->nTotalThreads;thread++) {
    node=(thread==PIC::Mesh::mesh->ThisThread) ? PIC::Mesh::mesh->ParallelNodesDistributionList[PIC::Mesh::mesh->ThisThread] : PIC::Mesh::mesh->DomainBoundaryLayerNodesList[thread];

    if (node==NULL) continue;

    for (;node!=NULL;node=node->nextNodeThisThread) {
      block=node->block;
      if (!block) continue;

      switch (_COMPILATION_MODE_) {
      case  _COMPILATION_MODE__MPI_:
        update_mpi(node);
        break;

      case _COMPILATION_MODE__HYBRID_:
        update_openmp(node);
        break;
      }
    }  //      node=node->nextNodeThisThread;
  }//for (int thread=0;thread<PIC::Mesh::mesh->nTotalThreads;thread++)

#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  //_PIC_TEMP_PARTICLE_LIST_MODE__SHARED_: all lists are linked, the threads share the lists again
  if (PIC::Mesh::cDataBlockAMR_static_data::SharedTempListEpoch!=0) {
    PIC::Mesh::cDataBlockAMR_static_data::SharedTempListEpoch=0;
    PIC::Mesh::cDataBlockAMR::ClearSharedModeForeignLists(0);
  }
#endif
}

#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
//====================================================
// Resume the particles that stopped at a block face during the preceding
// mover/exchange sweep.  This is deliberately a separate list traversal from
// MoveParticles(): completed particles have a zero marker and must not receive
// a second full timestep in the same outer AMPS iteration.
long int PIC::Mover::MoveParticlesWithLocalTimeStepContinuation() {
  long int movedParticleCount=0;
  const int cellCount=
      _BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;

  for (int blockIndex=0;
       blockIndex<PIC::DomainBlockDecomposition::nLocalBlocks;
       blockIndex++) {
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=
        PIC::DomainBlockDecomposition::BlockTable[blockIndex];
    PIC::Mesh::cDataBlockAMR *block=node->block;
    if (block==NULL) continue;

    for (int cellIndex=0;cellIndex<cellCount;cellIndex++) {
      long int &firstParticle=block->FirstCellParticleTable[cellIndex];
      long int ptr=firstParticle;

      while (ptr!=-1) {
        // Save next before removing ptr from the doubly linked source list.
        // DispatchParticleMover() may delete ptr or reuse all of its link
        // fields when inserting it into a destination temp list.
        const long int next=PIC::ParticleBuffer::GetNext(ptr);
        PIC::ParticleBuffer::byte *particleData=
            PIC::ParticleBuffer::GetParticleDataPointer(ptr);
        const double fraction=GetLocalTimeStepRemainderFraction(particleData);

        if (fraction>0.0) {
          if (!std::isfinite(fraction) || fraction>1.0) {
            exit(__LINE__,__FILE__,
                "invalid particle continuation fraction");
          }

          const int species=PIC::ParticleBuffer::GetI(particleData);
          const double localTimeStep=block->GetLocalTimeStep(species);
          if (!(localTimeStep>0.0) || !std::isfinite(localTimeStep)) {
            exit(__LINE__,__FILE__,
                "invalid destination timestep for particle continuation");
          }

          PIC::ParticleBuffer::ExcludeParticleFromList(ptr,firstParticle);

          // Clear before dispatch.  If the particle finishes locally it stays
          // zero; if it reaches another face the mover replaces it with the
          // next destination fraction.  This makes the field a precise state
          // flag rather than a historical value.
          SetLocalTimeStepRemainderFraction(0.0,particleData);
          DispatchParticleMover(ptr,fraction*localTimeStep,node);
          if (LocalTimeStepFluxDiagnostic.Enabled) {
            LocalTimeStepFluxDiagnostic.ContinuationMovedParticleCount++;
            if (!PIC::ParticleBuffer::IsParticleAllocated(particleData))
              LocalTimeStepFluxDiagnostic.ContinuationDeletedParticleCount++;
          }
          movedParticleCount++;
        }

        ptr=next;
      }
    }
  }

  // Continuation movers use the normal temp lists.  Unlike MoveParticles(),
  // most FirstCellParticleTable entries still contain completed particles, so
  // concatenate rather than overwrite them.
  CommitTempParticleMovingListsToFirstCellParticleTable();
  return movedParticleCount;
}

//====================================================
// Count unfinished particles on both locally owned blocks and remote boundary
// layers.  A particle staged in a boundary-layer block has not yet been sent;
// including it keeps the collective continuation loop alive for the required
// next exchange.
long int PIC::Mover::CountLocalTimeStepContinuationParticles() {
  long int count=0;
  const int cellCount=
      _BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;

  for (int thread=0;thread<PIC::Mesh::mesh->nTotalThreads;thread++) {
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=
        (thread==PIC::Mesh::mesh->ThisThread) ?
        PIC::Mesh::mesh->ParallelNodesDistributionList[thread] :
        PIC::Mesh::mesh->DomainBoundaryLayerNodesList[thread];

    for (;node!=NULL;node=node->nextNodeThisThread) {
      PIC::Mesh::cDataBlockAMR *block=node->block;
      if (block==NULL) continue;

      for (int cellIndex=0;cellIndex<cellCount;cellIndex++) {
        for (long int ptr=block->FirstCellParticleTable[cellIndex];ptr!=-1;
             ptr=PIC::ParticleBuffer::GetNext(ptr)) {
          PIC::ParticleBuffer::byte *particleData=
              PIC::ParticleBuffer::GetParticleDataPointer(ptr);
          const double fraction=
              GetLocalTimeStepRemainderFraction(particleData);
          if (fraction>0.0) count++;
          else if (fraction<0.0 || !std::isfinite(fraction)) {
            exit(__LINE__,__FILE__,
                "corrupt local-timestep continuation marker");
          }
        }
      }
    }
  }

  return count;
}
#else
// Legacy builds do not reserve continuation storage.  These no-op definitions
// keep the public mover interface linkable without altering any particle data.
long int PIC::Mover::MoveParticlesWithLocalTimeStepContinuation() {return 0;}
long int PIC::Mover::CountLocalTimeStepContinuationParticles() {return 0;}
#endif


//====================================================
//not forces, constant time step, constant particle weight
int PIC::Mover::UniformWeight_UniformTimeStep_noForce_TraceTrajectory_BoundaryInjection(long int ptr,double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode,bool FirstBoundaryFlag) {
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* newNode;
  double dtMin=-1.0,dtTemp;
  PIC::ParticleBuffer::byte *ParticleData;
  double v[3],x[3]={0.0,0.0,0.0},*xminBlock,*xmaxBlock;
  int iNeibNode[3],neibNodeDirection,idim,nface_dtMin=-1;

  long int LocalCellNumber;
  int i,j,k;

  PIC::Mesh::cDataCenterNode *cell;
  bool MovingTimeFinished=false;
  const int trajectoryEventCallbackCount=
      (QueryTrajectoryEvent!=NULL ? 1 : 0)+
      (AdvanceTrajectoryEvent!=NULL ? 1 : 0)+
      (ProcessTrajectoryEvent!=NULL ? 1 : 0);
  if (trajectoryEventCallbackCount!=0 && trajectoryEventCallbackCount!=3)
    exit(__LINE__,__FILE__,
        "incomplete trajectory-event callback set in first-order mover");
  const bool trajectoryEventsEnabled=QueryTrajectoryEvent!=NULL;
#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
  // Siblings created at a face cannot be linked into cell lists until the
  // original particle reaches the normal mover epilogue.  Holding their
  // buffer indices here preserves the existing list-ownership contract.
  std::vector<long int> localTimeStepClones;
#endif

  static long int nCallCounter=0;
  nCallCounter++;

  //the descriptors of the internal surfaces
  cInternalBoundaryConditionsDescriptor *InternalBoundaryDescriptor,*InternalBoundaryDescriptor_dtMin=NULL,*lastInternalBoundaryDescriptor=NULL;

  // A body-of-rotation descriptor is part of the shared boundary enum and
  // switch below for every compiled dimension.  The corresponding pointer
  // must therefore be declared independently of the dimension-specific
  // spherical representation; lower-dimensional decks may keep the list
  // empty, but the translation unit still has to type-check the switch.
  cInternalRotationBodyData *Nucleus;

  //spherical internal surface
#if DIM == 3
  cInternalSphericalData *Sphere;
#elif DIM == 2
  exit(__LINE__,__FILE__,"not yet");
#else
  cInternalSphere1DData *Sphere1D;
#endif

  double radiusSphere,*x0Sphere;
  double a,b,c,d,dx,dy,dz,sqrt_d,dt1;

  double *x0Nucleus,*lNucleus;
  double xmin,xmax,rSurface;

#define _UNDEFINED_MIN_DT_INTERSECTION_CODE_UTSNFTT_        0
#define _BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_       1
#define _INTERNAL_SPHERE_MIN_DT_INTERSECTION_CODE_UTSNFTT_  2
#define _TRAJECTORY_EVENT_MIN_DT_INTERSECTION_CODE_UTSNFTT_ 3

  int ParticleIntersectionCode=_UNDEFINED_MIN_DT_INTERSECTION_CODE_UTSNFTT_;


  ParticleData=PIC::ParticleBuffer::GetParticleDataPointer(ptr);
  PIC::ParticleBuffer::GetV(v,ParticleData);
  PIC::ParticleBuffer::GetX(x,ParticleData);

  if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) {
    switch (_AMR_SYMMETRY_MODE_) {
    case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
      if ((LocalCellNumber=PIC::Mesh::mesh->FindCellIndex(x,i,j,k,startNode,false))==-1) exit(__LINE__,__FILE__,"Error: cannot find the cellwhere the particle is located4");
      break;
    case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
    {
      double r[3]={0.0,0.0,0.0};
      r[0]=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
      if ((LocalCellNumber=PIC::Mesh::mesh->FindCellIndex(r,i,j,k,startNode,false))==-1) exit(__LINE__,__FILE__,"Error: cannot find the cellwhere the particle is located4");
    }
    break;
    default:
      exit(__LINE__,__FILE__,"Error: the option is nor defined");
      break;
    }

    cell=startNode->block->GetCenterNode(LocalCellNumber);

    if (cell->Measure<=0.0) {
      cout << "$PREFIX:" << __FILE__<< __LINE__ << endl;
      exit(__LINE__,__FILE__,"Error: the cell measure is not initialized");
    }
  }

  while (MovingTimeFinished==false) {
    MovingLoop:

    if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) {
      //check the consistency of the particle mover
      int iTemp,jTemp,kTemp;

      switch(_AMR_SYMMETRY_MODE_) {
      case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
        if (PIC::Mesh::mesh->FindCellIndex(x,iTemp,jTemp,kTemp,startNode,false)==-1) {
          exit(__LINE__,__FILE__,"Error: the cell is not found");
        }
        break;
      case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
      {
        double r[3]={0.0,0.0,0.0};

        r[0]=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
        if (PIC::Mesh::mesh->FindCellIndex(r,iTemp,jTemp,kTemp,startNode,false)==-1) {
          exit(__LINE__,__FILE__,"Error: the cell is not found");
        }
      }
      break;
      default:
        exit(__LINE__,__FILE__,"Error: the option is nor defined");
      }

      if (startNode->block==NULL) exit(__LINE__,__FILE__,"Error: the block is not initialized");
    }



    xminBlock=startNode->xmin;
    xmaxBlock=startNode->xmax;

    MovingTimeFinished=true;
    dtMin=dtTotal,nface_dtMin=-1;
    InternalBoundaryDescriptor_dtMin=NULL;
    ParticleIntersectionCode=_UNDEFINED_MIN_DT_INTERSECTION_CODE_UTSNFTT_;

    // Species may change at an embedded trajectory event.  Re-read it at the
    // beginning of every segment so force, geometry, local timestep, and a
    // subsequent block-face transfer all use the committed post-event value.
    int spec=PIC::ParticleBuffer::GetI(ParticleData);
    double segmentLocalTimeStep=-1.0;
    if (trajectoryEventsEnabled) {
      if (spec<0 || spec>=PIC::nTotalSpecies)
        exit(__LINE__,__FILE__,
            "invalid particle species in trajectory-event capable mover");
      if (startNode==NULL || startNode->block==NULL)
        exit(__LINE__,__FILE__,
            "trajectory-event capable mover requires an allocated start block");
      segmentLocalTimeStep=startNode->block->GetLocalTimeStep(spec);
      if (!(segmentLocalTimeStep>0.0) ||
          !std::isfinite(segmentLocalTimeStep))
        exit(__LINE__,__FILE__,
            "invalid local timestep in trajectory-event capable mover");
    }

#if _PIC_PARTICLE_MOVER__FORCE_INTEGRTAION_MODE_ == _PIC_PARTICLE_MOVER__FORCE_INTEGRTAION_MODE__ON_
    double accl[3],vv;
    _PIC_PARTICLE_MOVER__TOTAL_PARTICLE_ACCELERATION_(accl,spec,ptr,x,v,startNode);

    a=sqrt(accl[0]*accl[0]+accl[1]*accl[1]+accl[2]*accl[2]);
    vv=sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
    if (a*dtMin>0.2*vv) dtMin=0.2*vv/a;
#endif


    //Calculate the time of flight to the nearest block's face
#if DIM == 1

    switch (_AMR_SYMMETRY_MODE_) {
    case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
      if (fabs(v[0])>0.0) {
        dtTemp=(xminBlock[0]-x[0])/v[0];
        if ((0.0<dtTemp)&&(dtTemp<dtMin)) dtMin=dtTemp,nface_dtMin=0,ParticleIntersectionCode=_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,MovingTimeFinished=false;

        dtTemp=(xmaxBlock[0]-x[0])/v[0];
        if ((0.0<dtTemp)&&(dtTemp<dtMin)) dtMin=dtTemp,nface_dtMin=1,ParticleIntersectionCode=_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,MovingTimeFinished=false;
      }
      break;
    case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
      // Test each radial face with independent quadratic coefficients.  The
      // helper uses the full Cartesian state even though the AMR coordinate
      // is one-dimensional radius.
      if (GetFirstPositiveSphereIntersection(x,v,xminBlock[0],dtMin,dtTemp))
        dtMin=dtTemp,nface_dtMin=0,
        ParticleIntersectionCode=_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,
        MovingTimeFinished=false;

      if (GetFirstPositiveSphereIntersection(x,v,xmaxBlock[0],dtMin,dtTemp))
        dtMin=dtTemp,nface_dtMin=1,
        ParticleIntersectionCode=_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,
        MovingTimeFinished=false;
      break;
    default:
      exit(__LINE__,__FILE__,"Error: the option is not recognized");
      break;
    }

#elif DIM == 2
    exit(__LINE__,__FILE__,"not implemented");
#elif DIM == 3

    for (idim=0;idim<DIM;idim++) if (fabs(v[idim])>0.0) {
      //nface=0,2,4
      dtTemp=(xminBlock[idim]-x[idim])/v[idim];
      if ((0.0<dtTemp)&&(dtTemp<dtMin)) dtMin=dtTemp,nface_dtMin=2*idim,ParticleIntersectionCode=_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,MovingTimeFinished=false;

      //nface=1,3,5
      dtTemp=(xmaxBlock[idim]-x[idim])/v[idim];
      if ((0.0<dtTemp)&&(dtTemp<dtMin)) dtMin=dtTemp,nface_dtMin=1+2*idim,ParticleIntersectionCode=_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,MovingTimeFinished=false;

    }

#else
    exit(__LINE__,__FILE__,"Error: unknown value of DIM");
#endif


    //Calculate the time of flight to the nearest internal surface
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
    if (FirstBoundaryFlag==false) for (InternalBoundaryDescriptor=startNode->InternalBoundaryDescriptorList;InternalBoundaryDescriptor!=NULL;InternalBoundaryDescriptor=InternalBoundaryDescriptor->nextInternalBCelement) {
      if (InternalBoundaryDescriptor==lastInternalBoundaryDescriptor) continue;

      switch (InternalBoundaryDescriptor->BondaryType) {
      case _INTERNAL_BOUNDARY_TYPE_SPHERE_: case _INTERNAL_BOUNDARY_TYPE_1D_SPHERE_:

#if DIM == 3
        Sphere=(cInternalSphericalData*)(InternalBoundaryDescriptor->BoundaryElement);
        Sphere->GetSphereGeometricalParameters(x0Sphere,radiusSphere);
#elif DIM == 2
        exit(__LINE__,__FILE__,"not implemented");
#else
        Sphere1D=(cInternalSphere1DData*)(InternalBoundaryDescriptor->BoundaryElement);
        Sphere1D->GetSphereGeometricalParameters(x0Sphere,radiusSphere);
#endif

        dx=x[0]-x0Sphere[0],dy=x[1]-x0Sphere[1],dz=x[2]-x0Sphere[2];
        a=v[0]*v[0]+v[1]*v[1]+v[2]*v[2];
        b=2.0*(v[0]*dx+v[1]*dy+v[2]*dz);
        c=dx*dx+dy*dy+dz*dz-radiusSphere*radiusSphere;

        if (c<0.0) {
          //the particle is inside the sphese
          //1. project the particle on the surface of the spehre
          //2. apply boundary conditions

          double l=0.0;
          int code;

          l=sqrt(dx*dx+dy*dy+dz*dz);
          l=(radiusSphere+PIC::Mesh::mesh->EPS)/l;

          x[0]=x0Sphere[0]+l*dx;
          x[1]=x0Sphere[1]+l*dy;
          x[2]=x0Sphere[2]+l*dz;
          startNode=PIC::Mesh::mesh->findTreeNode(x,startNode);

          FirstBoundaryFlag=true;
#if DIM == 3
          code=Sphere->ParticleSphereInteraction(spec,ptr,x,v,dtTotal,(void*)startNode,InternalBoundaryDescriptor->BoundaryElement);
#elif DIM == 2
          exit(__LINE__,__FILE__,"not implemented");
#else
          code=Sphere1D->ParticleSphereInteraction(spec,ptr,x,v,dtTotal,(void*)startNode,InternalBoundaryDescriptor->BoundaryElement);
#endif

          if (code==_PARTICLE_DELETED_ON_THE_FACE_) {
            // Surface callbacks report the physical outcome but do not own
            // particle-buffer storage.  Match the second-order/Boris movers:
            // release an absorbed particle before returning the mover's loss
            // status, otherwise it remains allocated but belongs to no cell
            // list and CheckParticleList() fails after surface sticking.
            PIC::ParticleBuffer::DeleteParticle(ptr);
            return _PARTICLE_LEFT_THE_DOMAIN_;
          }

          goto MovingLoop;
        }

        d=b*b-4.0*a*c;

        if (d<0.0) {
          if (4.0*a*pow(PIC::Mesh::mesh->EPS,2)>-d) d=0.0; //equvalent to |EPS/particle speed| > sqrt(|d|)/(2a) -> the particle is within the distance of EPS from the surface's boundary
          else continue;
        }

        if (b<0.0) a*=-1.0,b*=-1.0,c*=-1.0;

        sqrt_d=sqrt(d);
        dtTemp=-(b+sqrt_d)/(2.0*a);

        dt1=-2.0*c/(b+sqrt_d);
        if ((dtTemp<0.0)||((dt1>0.0)&&(dt1<dtTemp))) {
          dtTemp=dt1;
        }

        if ((0.0<dtTemp)&&(dtTemp<dtMin)) {
          dtMin=dtTemp,InternalBoundaryDescriptor_dtMin=InternalBoundaryDescriptor;
          ParticleIntersectionCode=_INTERNAL_SPHERE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,MovingTimeFinished=false;
        }

        break;
      case _INTERNAL_BOUNDARY_TYPE_BODY_OF_ROTATION_:
        Nucleus=(cInternalRotationBodyData*)(InternalBoundaryDescriptor->BoundaryElement);
        Nucleus->GetSphereGeometricalParameters(x0Nucleus,lNucleus,xmin,xmax);

        Nucleus->SurfaceCurve(rSurface,x[0]);
        if(xmin<=x[0] && xmax>=x[0] && rSurface>sqrt(x[1]*x[1]+x[2]*x[2])) {
          //the particle is inside the nucleus                                                                                                                  
          PIC::ParticleBuffer::DeleteParticle(ptr);
          return _PARTICLE_LEFT_THE_DOMAIN_;
        }

        break;
      default:
        exit(__LINE__,__FILE__,"Error: undetermined internal boundary type");
      }
    }
#endif

    // Let an application event compete with the already resolved geometric
    // segment.  Query is a preview and must not update its particle state;
    // only Advance below commits elapsed time.  Strictly earlier events win.
    // Exact equality intentionally leaves a face/internal-surface event first,
    // so flux resampling and MPI ownership transfer still see the pre-event
    // species.  The copied zero event clock is then processed at the start of
    // the next continuation.  Equality at an ordinary timestep endpoint has
    // no competing geometry and therefore remains a real event.
    if (trajectoryEventsEnabled) {
      double eventTime=-1.0;
      const int eventStatus=QueryTrajectoryEvent(ptr,spec,startNode,
          segmentLocalTimeStep,dtMin,eventTime);
      if (eventStatus!=TrajectoryEventNone &&
          eventStatus!=TrajectoryEventPending)
        exit(__LINE__,__FILE__,
            "trajectory-event query returned an unsupported status");
      if (eventStatus==TrajectoryEventPending) {
        const double tolerance=64.0*std::numeric_limits<double>::epsilon()*
            std::max(std::fabs(dtMin),std::fabs(segmentLocalTimeStep));
        if (!std::isfinite(eventTime) || eventTime<0.0 ||
            eventTime>dtMin+tolerance)
          exit(__LINE__,__FILE__,
              "trajectory-event query returned a time outside the segment");
        if (eventTime>dtMin) eventTime=dtMin;
        if (eventTime<dtMin ||
            (eventTime==dtMin &&
             ParticleIntersectionCode==
                 _UNDEFINED_MIN_DT_INTERSECTION_CODE_UTSNFTT_)) {
          dtMin=eventTime;
          ParticleIntersectionCode=
              _TRAJECTORY_EVENT_MIN_DT_INTERSECTION_CODE_UTSNFTT_;
          MovingTimeFinished=false;
        }
      }
    }

    //advance the particle's position
    for (idim=0;idim<3;idim++) {

      x[idim]+=dtMin*v[idim];
    }

    FirstBoundaryFlag=false;

    if (_PIC_PARTICLE_MOVER__FORCE_INTEGRTAION_MODE_ == _PIC_PARTICLE_MOVER__FORCE_INTEGRTAION_MODE__ON_) {
      v[0]+=dtMin*accl[0],v[1]+=dtMin*accl[1],v[2]+=dtMin*accl[2];
    }

    // Commit the event clock before any face transfer clones the particle or
    // an ownership exchange serializes it.  A zero-time due event performs no
    // clock advance; ProcessTrajectoryEvent below must clear that event.
    if (trajectoryEventsEnabled && dtMin>0.0)
      AdvanceTrajectoryEvent(ptr,spec,startNode,segmentLocalTimeStep,dtMin);

    //adjust the particle moving time
    dtTotal-=dtMin;

    if (trajectoryEventsEnabled && dtTotal<0.0) {
      const double tolerance=64.0*std::numeric_limits<double>::epsilon()*
          std::max(std::fabs(dtMin),std::fabs(segmentLocalTimeStep));
      if (dtTotal < -tolerance)
        exit(__LINE__,__FILE__,
            "trajectory event advanced beyond the remaining mover interval");
      dtTotal=0.0;
    }

    //interaction with the faces of the block and internal surfaces
    if (ParticleIntersectionCode==
        _TRAJECTORY_EVENT_MIN_DT_INTERSECTION_CODE_UTSNFTT_) {
      const int eventResult=ProcessTrajectoryEvent(ptr,x,v,spec,startNode,
          segmentLocalTimeStep,dtTotal);
      if (eventResult==TrajectoryEventDelete) {
        // The callback reports physics only.  The mover remains the sole owner
        // of particle-buffer deletion and list insertion, matching every
        // surface/boundary path in this routine.
        if (!PIC::ParticleBuffer::IsParticleAllocated(ParticleData))
          exit(__LINE__,__FILE__,
              "trajectory-event delete callback released the particle");
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      }
      if (eventResult!=TrajectoryEventContinue)
        exit(__LINE__,__FILE__,
            "trajectory-event processor returned an unsupported result");
      if (!PIC::ParticleBuffer::IsParticleAllocated(ParticleData) ||
          spec<0 || spec>=PIC::nTotalSpecies ||
          PIC::ParticleBuffer::GetI(ParticleData)!=spec ||
          !std::isfinite(dtTotal) || dtTotal<0.0)
        exit(__LINE__,__FILE__,
            "trajectory-event processor committed an invalid particle state");
      for (int dimension=0;dimension<3;dimension++)
        if (!std::isfinite(x[dimension]) || !std::isfinite(v[dimension]))
          exit(__LINE__,__FILE__,
              "trajectory-event processor committed nonfinite phase space");
#if _INDIVIDUAL_PARTICLE_WEIGHT_MODE_ == _INDIVIDUAL_PARTICLE_WEIGHT_ON_
      {
        const double correction=
            PIC::ParticleBuffer::GetIndividualStatWeightCorrection(
                ParticleData);
        if (!(correction>0.0) || !std::isfinite(correction))
          exit(__LINE__,__FILE__,
              "trajectory-event processor committed an invalid correction");
      }
#endif

      // A due-zero event must be consumed exactly once.  Re-querying a zero
      // segment is side-effect-free and catches a callback that forgot to
      // clear its marker before the mover could enter an infinite loop.
      double repeatedEventTime=-1.0;
      const int repeatedStatus=QueryTrajectoryEvent(ptr,spec,startNode,
          startNode->block->GetLocalTimeStep(spec),0.0,repeatedEventTime);
      if (repeatedStatus!=TrajectoryEventNone)
        exit(__LINE__,__FILE__,
            "trajectory-event processor did not clear the due event");

      // Process may convert from a parent to a product timestep.  It owns the
      // corresponding rescaling of dtTotal; the next loop recomputes forces,
      // geometry, and local timestep from the new species.  With no interval
      // left, normal epilogue insertion is sufficient.
      MovingTimeFinished=(dtTotal==0.0);
    }
    else if (ParticleIntersectionCode==_INTERNAL_SPHERE_MIN_DT_INTERSECTION_CODE_UTSNFTT_) {
      int code;

      FirstBoundaryFlag=true;

      lastInternalBoundaryDescriptor=InternalBoundaryDescriptor_dtMin;

#if DIM == 3
      code=((cInternalSphericalData*)(InternalBoundaryDescriptor_dtMin->BoundaryElement))->ParticleSphereInteraction(spec,ptr,x,v,dtTotal,(void*)startNode,InternalBoundaryDescriptor_dtMin->BoundaryElement);
#elif DIM == 2
      exit(__LINE__,__FILE__,"not implemented");
#else
      code=((cInternalSphere1DData*)(InternalBoundaryDescriptor_dtMin->BoundaryElement))->ParticleSphereInteraction(spec,ptr,x,v,dtTotal,(void*)startNode,InternalBoundaryDescriptor_dtMin->BoundaryElement);
#endif

      if (code==_PARTICLE_DELETED_ON_THE_FACE_) {
        // This is the normal intersection path corresponding to the
        // inside-sphere recovery above.  The mover owns buffer deletion for a
        // callback-reported absorbed particle; keep both paths identical so
        // every allocated particle is either listed or returned to the pool.
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      }

      switch(_AMR_SYMMETRY_MODE_) {
      case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
        startNode=PIC::Mesh::mesh->findTreeNode(x,startNode);
        break;
      case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
      {
        double r[3]={0.0,0.0,0.0};
        r[0]=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
        startNode=PIC::Mesh::mesh->findTreeNode(r,startNode);
      }
      break;
      default:
        exit(__LINE__,__FILE__,"Error: the option is not defined");
      }
    }
    else if (ParticleIntersectionCode==_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_) {
      iNeibNode[0]=0,iNeibNode[1]=0,iNeibNode[2]=0;
      neibNodeDirection=(int)(nface_dtMin/2);
      iNeibNode[neibNodeDirection]=(nface_dtMin-2*neibNodeDirection==0) ? -1 : 1;


      double xProbe[3]={x[0],x[1],x[2]};
      xProbe[neibNodeDirection]+=(startNode->xmax[neibNodeDirection]-startNode->xmin[neibNodeDirection])*iNeibNode[neibNodeDirection]/100.0;

      switch(_AMR_SYMMETRY_MODE_) {
      case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_: 
        newNode=PIC::Mesh::mesh->findTreeNode(xProbe,startNode);
        break;
      case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
      {
        double rProbe[3]={0.0,0.0,0.0};
        // The AMR coordinate in DIM1 spherical symmetry is radius, not the
        // Cartesian x direction.  Probe radially across the face; adding the
        // offset only to Cartesian x can remain on the old side for a
        // trajectory with a large transverse component.
        rProbe[0]=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2])+
            iNeibNode[neibNodeDirection]*
            (startNode->xmax[0]-startNode->xmin[0])/100.0;
        newNode=PIC::Mesh::mesh->findTreeNode(rProbe,startNode);
      }
      break;
      default:
        exit(__LINE__,__FILE__,"Error: the option is nor defined");
      }

      if (newNode==NULL) {
        //the particle left the computational domain
#if DIM == 1 && _AMR_SYMMETRY_MODE_ == _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_ && \
    _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ == _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__USER_FUNCTION_
        // The application decides at both radial domain faces.  Its callback
        // works in the local radial frame, where the face normal is along x,
        // so rotate the Cartesian crossing state before calling it.
        NormalizeSphericalParticleState(x,v);
        const int boundaryCode=ProcessOutsideDomainParticles(ptr,x,v,
            nface_dtMin,startNode);

        if (boundaryCode==_PARTICLE_REJECTED_ON_THE_FACE_) {
          // Finish the remaining interval in the same block, starting just
          // inside the face so that this crossing is not detected again.
          x[0]=(nface_dtMin==0) ? startNode->xmin[0]+PIC::Mesh::mesh->EPS :
              startNode->xmax[0]-PIC::Mesh::mesh->EPS;
          continue;
        }
        if (boundaryCode!=_PARTICLE_DELETED_ON_THE_FACE_)
          exit(__LINE__,__FILE__,
              "domain-boundary callback returned an unsupported status");
#endif
        PIC::ParticleEvents::RecordDomainExit(ptr,startNode,x,v);
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      }

      xminBlock=newNode->xmin;
      xmaxBlock=newNode->xmax;

      if (_PIC_DEBUGGER_MODE_ ==  _PIC_DEBUGGER_MODE_ON_) {
        //check if the new particle coordiname is within the new block. In spherical symmetry the AMR coordinate
        //is the radius, while x is the Cartesian point on the radial face (it is rotated to (r,0,0) only at the
        //end of the move): a particle that crosses the face with a transverse displacement has x[0]<r
        const double xBlockCoordinate0=(_AMR_SYMMETRY_MODE_==_AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_) ?
            sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]) : x[0];

        if ((xBlockCoordinate0<xminBlock[0]-PIC::Mesh::mesh->EPS)||(xBlockCoordinate0>xmaxBlock[0]+PIC::Mesh::mesh->EPS)
#if DIM > 1
            || (x[1]<xminBlock[1]-PIC::Mesh::mesh->EPS)||(x[1]>xmaxBlock[1]+PIC::Mesh::mesh->EPS)
#endif
#if DIM > 2
            || (x[2]<xminBlock[2]-PIC::Mesh::mesh->EPS)||(x[2]>xmaxBlock[2]+PIC::Mesh::mesh->EPS)
#endif
        ) {
          exit(__LINE__,__FILE__,"Error: the new particles' coordinates are outside of the block");
        }
      }

      //move the particle's position exactly to the block's face
      switch(_AMR_SYMMETRY_MODE_) {
      case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
        for (idim=0;idim<DIM;idim++) {
          if (x[idim]<=xminBlock[idim]) x[idim]=xminBlock[idim]+PIC::Mesh::mesh->EPS;
          if (x[idim]>=xmaxBlock[idim]) x[idim]=xmaxBlock[idim]-PIC::Mesh::mesh->EPS;
        }
        break;
      case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
      {
        double r2=x[0]*x[0]+x[1]*x[1]+x[2]*x[2];

        if (r2<=xminBlock[0]*xminBlock[0]) {
          double c=(xminBlock[0]+PIC::Mesh::mesh->EPS)/sqrt(r2);
          x[0]*=c,x[1]*=c,x[2]*=c;
        }

        if (r2>=xmaxBlock[0]*xmaxBlock[0]){
          double c=(xmaxBlock[0]-PIC::Mesh::mesh->EPS)/sqrt(r2);
          x[0]*=c,x[1]*=c,x[2]*=c;
        }
      }
      break;
      default:
        exit(__LINE__,__FILE__,"Error: the option is nor defined");
        break;
      }

#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
      // Stop at every block interface.  PrepareLocalTimeStepFaceTransfer()
      // rescales the unused interval and performs split/roulette before any
      // particle enters the destination list.  The continuation manager will
      // resume it after local list commit or MPI ownership transfer, avoiding
      // traversal beyond the one allocated remote boundary layer.
#if DIM == 1
      if (_AMR_SYMMETRY_MODE_==_AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_)
        NormalizeSphericalParticleState(x,v);
#endif
      if (!PrepareLocalTimeStepFaceTransfer(ptr,spec,startNode,newNode,x,v,
              dtTotal,localTimeStepClones)) {
        return _PARTICLE_LEFT_THE_DOMAIN_;
      }
      MovingTimeFinished=true;
#endif

      //adjust the value of 'startNode'
      startNode=newNode;
    }
    else {
      switch (_AMR_SYMMETRY_MODE_) {
      case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
        startNode = PIC::Mesh::mesh->findTreeNode(x, startNode);
        break;
      case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
      {
        double r[3] = {0.0, 0.0, 0.0};
        r[0] = sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
        startNode = PIC::Mesh::mesh->findTreeNode(r, startNode);
      }
      break;
      default:
        exit(__LINE__, __FILE__, "Error: the option is nor defined");
        break;
      }
    }
  }




  //Rotate particle position and velocity when symmetry is accounted
  switch (_AMR_SYMMETRY_MODE_) {
  case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
    //do nothing
    break;
  case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
  {
    double r,l,v1[3],cosTz,sinTz,cosTy,sinTy;

    r=sqrt(pow(x[0],2)+pow(x[1],2)+pow(x[2],2));

    if (r>1.0E-20) {
      double xfinal[3];

      xfinal[0]=x[0]/r,xfinal[1]=x[1]/r,xfinal[2]=x[2]/r;
      l=sqrt(pow(xfinal[0],2)+pow(xfinal[1],2));

      if (l>1.0E-20) {
        cosTz=xfinal[0]/l,sinTz=xfinal[1]/l;
        cosTy=l,sinTy=xfinal[2];
      }
      else cosTz=1.0,sinTz=0.0,sinTy=xfinal[2],cosTy=0.0;

      v1[0]=cosTy*cosTz*v[0]+cosTy*sinTz*v[1]+sinTy*v[2];
      v1[1]=-sinTz*v[0]+cosTz*v[1];
      v1[2]=-sinTy*cosTz*v[0]-sinTy*sinTz*v[1]+cosTy*v[2];

      v[0]=v1[0],v[1]=v1[1],v[2]=v1[2];
      x[0]=r,x[1]=0.0,x[2]=0.0;
    }
  }
  break;
  default:
    exit(__LINE__,__FILE__,"Error: the option is not found");
  }

  //finish the trajectory integration procedure
  PIC::Mesh::cDataBlockAMR *block;

  // `startNode` is the authoritative leaf after every trajectory segment.
  // In particular, a sphere interaction can re-emit the particle and update
  // startNode without assigning `newNode`; the latter is only a temporary
  // block-face neighbor and can therefore be NULL or stale at loop exit.
  // The insertion code immediately below already uses startNode->block, so
  // derive the cell indices from that same node to keep position, cell, and
  // destination list consistent on every MPI rank.
  if ((LocalCellNumber=PIC::Mesh::mesh->FindCellIndex(x,i,j,k,startNode,false))==-1) exit(__LINE__,__FILE__,"Error: cannot find the cellwhere the particle is located");

  if ((block=startNode->block)==NULL) {
    exit(__LINE__,__FILE__,"Error: the block is empty. Most probably hte tiime step is too long");
  }

#if _PIC_MOVER__MPI_MULTITHREAD_ == _PIC_MODE_ON_
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  long int tempFirstCellParticle=atomic_exchange(block->tempParticleMovingListTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k),ptr);
  PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);

  if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
  long int tempFirstCellParticle,*tempFirstCellParticlePtr;

  tempFirstCellParticlePtr=block->tempParticleMovingListTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k);
  tempFirstCellParticle=(*tempFirstCellParticlePtr);

  PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);
  *tempFirstCellParticlePtr=ptr;

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable* ThreadTempParticleMovingData=block->GetTempParticleMovingListMultiThreadTable(omp_get_thread_num(),i,j,k);

  PIC::ParticleBuffer::SetNext(ThreadTempParticleMovingData->first,ParticleData);
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  if (ThreadTempParticleMovingData->last==-1) ThreadTempParticleMovingData->last=ptr;
  if (ThreadTempParticleMovingData->first!=-1) PIC::ParticleBuffer::SetPrev(ptr,ThreadTempParticleMovingData->first);
  ThreadTempParticleMovingData->first=ptr;
#else
#error The option is unknown
#endif



  PIC::ParticleBuffer::SetV(v,ParticleData);
  PIC::ParticleBuffer::SetX(x,ParticleData);

#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
  // Insert cloned interface particles through the same epilogue as an
  // ordinary particle.  A zero flight interval performs only symmetry
  // normalization and list insertion; the copied positive remainder marker
  // is left untouched for the continuation sweep.
  for (std::vector<long int>::const_iterator clone=
           localTimeStepClones.begin();
       clone!=localTimeStepClones.end();++clone) {
    UniformWeight_UniformTimeStep_noForce_TraceTrajectory_BoundaryInjection(
        *clone,0.0,startNode,false);
  }
#endif





  //=====================  DEBUG =========================
  if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) {
    cell=startNode->block->GetCenterNode(LocalCellNumber);

    if ((cell->Measure<=0.0)&&(startNode->Thread==PIC::Mesh::mesh->ThisThread)) {
      cout << "$PREFIX:" << __FILE__<< __LINE__ << endl;


      cout << "$PREFIX:Error: cell has zero volume (" <<__FILE__<< "@" << __LINE__ << ")" << endl;

      double r,rprobe[3]={0.0,0.0,0.0};
      int di,dj,dk;


      cout << "$PREFIX:x particle=";
      for (r=0.0,idim=0;idim<DIM;idim++) {
        r+=pow(x[idim],2);
        cout << x[idim] << " ";
      }

      cout << ", |x|= " << sqrt(r) << endl;

      for (dk=0;dk<=((DIM==3) ? 1 : 0);dk++) for (dj=0;dj<=((DIM>1) ? 1 : 0);dj++) for (di=0;di<=1;di++) {
        startNode->GetCornerNodePosition(rprobe,i+di,j+dj,k+dk);

        for (idim=0,r=0.0;idim<DIM;idim++) r+=pow(rprobe[idim],2);
        cout << "$PREFIX:Node ("<< i+di << "," << j+dj << "," << k+dk << "): r=" << rprobe[0] << "," << rprobe[1] << "," << rprobe[2] << ", |r|=" << sqrt(r) << endl;
      }


      exit(__LINE__,__FILE__,"Error: the cell measure is not initialized");
    }
  }

  return _PARTICLE_MOTION_FINISHED_;
}

int PIC::Mover::UniformWeight_UniformTimeStep_noForce_TraceTrajectory(long int ptr,double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode)  {
  return UniformWeight_UniformTimeStep_noForce_TraceTrajectory_BoundaryInjection(ptr,dtTotal,startNode,false);
}

int PIC::Mover::UniformWeight_UniformTimeStep_noForce(long int ptr,double dt,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode) {
  PIC::ParticleBuffer::byte *ParticleData;
  double v[3],x[3]={0.0,0.0,0.0},vinit[3],xinit[3];
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* newNode=NULL;
  long int LocalCellNumber;
  int i,j,k;
  PIC::Mesh::cDataCenterNode *cell;

  static long int nCallCounter=0;
  nCallCounter++;

  if  (_SIMULATION_TIME_STEP_MODE_ ==  _SPECIES_DEPENDENT_LOCAL_TIME_STEP_)
    exit(__LINE__,__FILE__,"Error: the function cannot be applied for such configuration");
  else if (_SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_)
    exit(__LINE__,__FILE__,"Error: the function cannot be applied for such configuration");



  ParticleData=PIC::ParticleBuffer::GetParticleDataPointer(ptr);
  PIC::ParticleBuffer::GetV(v,ParticleData);
  PIC::ParticleBuffer::GetX(x,ParticleData);

  //=====================  DEBUG =========================
  if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) {
    if ((LocalCellNumber=PIC::Mesh::mesh->FindCellIndex(x,i,j,k,startNode,false))==-1) exit(__LINE__,__FILE__,"Error: cannot find the cellwhere the particle is located4");
    cell=startNode->block->GetCenterNode(LocalCellNumber);

    if ((cell->Measure<=0.0)&&(startNode->Thread==PIC::Mesh::mesh->ThisThread)) {
      cout << "$PREFIX:Error: cell has zero volume (" <<__FILE__<< "@" << __LINE__ << ")" << endl;

      double r,rprobe[3]={0.0,0.0,0.0};
      int di,dj,dk,idim;


      cout << "$PREFIX:x particle=";
      for (r=0.0,idim=0;idim<DIM;idim++) {
        r+=pow(x[idim],2);
        cout << x[idim] << " ";
      }

      cout << ", |x|= " << sqrt(r) << endl;

      for (dk=0;dk<=((DIM==3) ? 1 : 0);dk++) for (dj=0;dj<=((DIM>1) ? 1 : 0);dj++) for (di=0;di<=1;di++) {
        startNode->GetCornerNodePosition(rprobe,i+di,j+dj,k+dk);

        for (idim=0,r=0.0;idim<DIM;idim++) r+=pow(rprobe[idim],2);
        cout << "$PREFIX:Node ("<< i+di << "," << j+dj << "," << k+dk << "): r=" << rprobe[0] << "," << rprobe[1] << "," << rprobe[2] << ", |r|=" << sqrt(r) << endl;
      }

      PIC::Mesh::mesh->InitCellMeasure(startNode);

      exit(__LINE__,__FILE__,"Error: the cell measure is not initialized");
    }
  }


#if _INTERNAL_BOUNDARY_MODE_ ==  _INTERNAL_BOUNDARY_MODE_ON_
  // A time-dependent surface is not represented in a node's static internal
  // boundary descriptor list.  Route every segment through the trajectory
  // tracer when an application installs that callback; otherwise a particle
  // could cross high terrain while both endpoint nodes remain outside the
  // minimum-radius safety core.
  if (FindMovingSurfaceIntersection!=NULL) {
    return UniformWeight_UniformTimeStep_noForce_TraceTrajectory_BoundaryInjection_SecondOrder(
        ptr,dt,startNode,false);
  }
  if (startNode->InternalBoundaryDescriptorList!=NULL) {
    return UniformWeight_UniformTimeStep_noForce_TraceTrajectory(ptr,dt,startNode);
  }
#endif


  double dtLeft=0.0;
  double accl[3];
  int spec;

  spec=PIC::ParticleBuffer::GetI(ParticleData);
  dtLeft=dt;

  while (dtLeft>0.0) {
    double aa,vv;

    dt=dtLeft;
    dtLeft=0.0;

    _PIC_PARTICLE_MOVER__TOTAL_PARTICLE_ACCELERATION_(accl,spec,ptr,x,v,startNode);

    aa=sqrt(accl[0]*accl[0]+accl[1]*accl[1]+accl[2]*accl[2]);
    vv=sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);

    if (aa*dt>0.2*vv) {
      dtLeft=dt;
      dt=0.2*vv/aa;
      dtLeft-=dt;
    }

    memcpy(vinit,v,3*sizeof(double));
    memcpy(xinit,x,3*sizeof(double));

    //advance the particle positions

    x[0]+=dt*v[0],x[1]+=dt*v[1],x[2]+=dt*v[2];

    //first order trajectory integration
#if _PIC_PARTICLE_MOVER__FORCE_INTEGRTAION_MODE_ == _PIC_PARTICLE_MOVER__FORCE_INTEGRTAION_MODE__ON_
    v[0]+=dt*accl[0],v[1]+=dt*accl[1],v[2]+=dt*accl[2];
#endif

    //determine the new particle location
    switch (_AMR_SYMMETRY_MODE_) {
    case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
      newNode=PIC::Mesh::mesh->findTreeNode(x,startNode);
      break;
    case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
    {
      double r[3]={0.0,0.0,0.0};

      r[0]=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
      newNode=PIC::Mesh::mesh->findTreeNode(r,startNode);
    }
    break;
    default:
      exit(__LINE__,__FILE__,"Error: the option is nor defined");
      break;
    }

    if (newNode==NULL) {
      //the particle left the computational domain
      PIC::ParticleBuffer::DeleteParticle(ptr);
      return _PARTICLE_LEFT_THE_DOMAIN_;
    }

    //Check if the newNode has cut cells
#if _INTERNAL_BOUNDARY_MODE_ ==  _INTERNAL_BOUNDARY_MODE_ON_
    if (newNode->InternalBoundaryDescriptorList!=NULL) {
      PIC::ParticleBuffer::SetV(vinit,ParticleData);
      PIC::ParticleBuffer::SetX(xinit,ParticleData);

      return UniformWeight_UniformTimeStep_noForce_TraceTrajectory(ptr,dt+dtLeft,startNode);
    }
#endif

    startNode=newNode;
  }

  //the particle is still within the computational domain:
  //Rotate particle position and velocity when symmetry is accounted
  switch(_AMR_SYMMETRY_MODE_) {
  case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
    //do nothing
    break;
  case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
  {
    double r,l,v1[3],cosTz,sinTz,cosTy,sinTy;

    r=sqrt(pow(x[0],2)+pow(x[1],2)+pow(x[2],2));

    if (r>1.0E-20) {
      double xfinal[3];

      xfinal[0]=x[0]/r,xfinal[1]=x[1]/r,xfinal[2]=x[2]/r;
      l=sqrt(pow(xfinal[0],2)+pow(xfinal[1],2));

      if (l>1.0E-20) {
        cosTz=xfinal[0]/l,sinTz=xfinal[1]/l;
        cosTy=l,sinTy=xfinal[2];
      }
      else cosTz=1.0,sinTz=0.0,sinTy=xfinal[2],cosTy=0.0;

      v1[0]=cosTy*cosTz*v[0]+cosTy*sinTz*v[1]+sinTy*v[2];
      v1[1]=-sinTz*v[0]+cosTz*v[1];
      v1[2]=-sinTy*cosTz*v[0]-sinTy*sinTz*v[1]+cosTy*v[2];

      v[0]=v1[0],v[1]=v1[1],v[2]=v1[2];
      x[0]=r,x[1]=0.0,x[2]=0.0;
    }
  }
  break;
  default:
    exit(__LINE__,__FILE__,"Error: the option is not found");
    break;
  }

  //finish the trajectory integration procedure
  PIC::Mesh::cDataBlockAMR *block;

  if ((LocalCellNumber=PIC::Mesh::mesh->FindCellIndex(x,i,j,k,newNode,false))==-1) exit(__LINE__,__FILE__,"Error: cannot find the cellwhere the particle is located");

  if ((block=startNode->block)==NULL) {
    exit(__LINE__,__FILE__,"Error: the block is empty. Most probably hte tiime step is too long");
  }

#if _PIC_MOVER__MPI_MULTITHREAD_ == _PIC_MODE_ON_
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  long int tempFirstCellParticle=atomic_exchange(block->tempParticleMovingListTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k),ptr);
  PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);

  if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
  long int tempFirstCellParticle,*tempFirstCellParticlePtr;

  tempFirstCellParticlePtr=block->tempParticleMovingListTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k);
  tempFirstCellParticle=(*tempFirstCellParticlePtr);

  PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);
  *tempFirstCellParticlePtr=ptr;


#elif _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable* ThreadTempParticleMovingData=block->GetTempParticleMovingListMultiThreadTable(omp_get_thread_num(),i,j,k);

  PIC::ParticleBuffer::SetNext(ThreadTempParticleMovingData->first,ParticleData);
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  if (ThreadTempParticleMovingData->last==-1) ThreadTempParticleMovingData->last=ptr;
  if (ThreadTempParticleMovingData->first!=-1) PIC::ParticleBuffer::SetPrev(ptr,ThreadTempParticleMovingData->first);
  ThreadTempParticleMovingData->first=ptr;
#else
#error The option is unknown
#endif

  PIC::ParticleBuffer::SetV(v,ParticleData);
  PIC::ParticleBuffer::SetX(x,ParticleData);

if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) { 
  cell=newNode->block->GetCenterNode(LocalCellNumber);

  if ((cell->Measure<=0.0)&&(newNode->Thread==PIC::Mesh::mesh->ThisThread)) {
    cout << "$PREFIX:" << __FILE__<< __LINE__ << endl;
    exit(__LINE__,__FILE__,"Error: the cell measure is not initialized");
  }
}

  return _PARTICLE_MOTION_FINISHED_;
}



//======================================================================================
int PIC::Mover::UniformWeight_UniformTimeStep_SecondOrder(long int ptr,double dt,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode) {
  // A moving terrain can intersect a trajectory even when the starting leaf
  // has no static boundary descriptor. Route the ACTUALLY SELECTED force
  // mover through its force-aware segment tracer whenever the application
  // installs moving geometry. The similarly named noForce entry alone is
  // insufficient: normal srcMoon dispatch does not select that entry.
  if (FindMovingSurfaceIntersection!=NULL)
    return UniformWeight_UniformTimeStep_noForce_TraceTrajectory_BoundaryInjection_SecondOrder(
        ptr,dt,startNode,false);
  PIC::ParticleBuffer::byte *ParticleData;
  double vInit[3],xInit[3]={0.0,0.0,0.0},vMiddle[3],xMiddle[3],vFinal[3],xFinal[3],dt2;
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* newNode=NULL,*middleNode=NULL;
  long int LocalCellNumber;
  int i,j,k;
  PIC::Mesh::cDataCenterNode *cell;
  bool IntegrationInterrupted=true;

#if  _SIMULATION_TIME_STEP_MODE_ ==  _SPECIES_DEPENDENT_LOCAL_TIME_STEP_
  exit(__LINE__,__FILE__,"Error: the function cannot be applied for such configuration");
#elif _SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_
  exit(__LINE__,__FILE__,"Error: the function cannot be applied for such configuration");
#endif


  ParticleData=PIC::ParticleBuffer::GetParticleDataPointer(ptr);
  PIC::ParticleBuffer::GetV(vInit,ParticleData);
  PIC::ParticleBuffer::GetX(xInit,ParticleData);

if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) { 
  if ((LocalCellNumber=PIC::Mesh::mesh->FindCellIndex(xInit,i,j,k,startNode,false))==-1) exit(__LINE__,__FILE__,"Error: cannot find the cellwhere the particle is located4");
  cell=startNode->block->GetCenterNode(LocalCellNumber);

  if ((cell->Measure<=0.0)&&(startNode->Thread==PIC::Mesh::mesh->ThisThread)) {
    cout << "$PREFIX:Error: cell has zero volume (" <<__FILE__<< "@" << __LINE__ << ")" << endl;

    double r,rprobe[3]={0.0,0.0,0.0};
    int di,dj,dk,idim;


    cout << "$PREFIX:x particle=";
    for (r=0.0,idim=0;idim<DIM;idim++) {
      r+=pow(xInit[idim],2);
      cout << xInit[idim] << " ";
    }

    cout << ", |x|= " << sqrt(r) << endl;

    for (dk=0;dk<=((DIM==3) ? 1 : 0);dk++) for (dj=0;dj<=((DIM>1) ? 1 : 0);dj++) for (di=0;di<=1;di++) {
      startNode->GetCornerNodePosition(rprobe,i+di,j+dj,k+dk);

      for (idim=0,r=0.0;idim<DIM;idim++) r+=pow(rprobe[idim],2);
      cout << "$PREFIX:Node ("<< i+di << "," << j+dj << "," << k+dk << "): r=" << rprobe[0] << "," << rprobe[1] << "," << rprobe[2] << ", |r|=" << sqrt(r) << endl;
    }

    PIC::Mesh::mesh->InitCellMeasure(startNode);

    exit(__LINE__,__FILE__,"Error: the cell measure is not initialized");
  }
}




#if _INTERNAL_BOUNDARY_MODE_ ==  _INTERNAL_BOUNDARY_MODE_ON_
  if (startNode->InternalBoundaryDescriptorList!=NULL) {
    return UniformWeight_UniformTimeStep_noForce_TraceTrajectory(ptr,dt,startNode);
  }
#endif


  double dtLeft=0.0;
  double accl[3];
  int spec;

  spec=PIC::ParticleBuffer::GetI(ParticleData);
  dtLeft=dt;

  while (IntegrationInterrupted==true) {
    double aa,vv;

    dt=dtLeft;
    dtLeft=0.0;
    IntegrationInterrupted=false;

    _PIC_PARTICLE_MOVER__TOTAL_PARTICLE_ACCELERATION_(accl,spec,ptr,xInit,vInit,startNode);

    aa=sqrt(accl[0]*accl[0]+accl[1]*accl[1]+accl[2]*accl[2]);
    vv=sqrt(vInit[0]*vInit[0]+vInit[1]*vInit[1]+vInit[2]*vInit[2]);

    if (aa*dt>2.0*vv) {
      dtLeft=dt;
      dt=2.0*vv/aa;
      dtLeft-=dt;
      IntegrationInterrupted=true;
    }


    //predictor
    dt2=dt/2.0;
    xMiddle[0]=xInit[0]+dt2*vInit[0];
    xMiddle[1]=xInit[1]+dt2*vInit[1];
    xMiddle[2]=xInit[2]+dt2*vInit[2];

    vMiddle[0]=vInit[0]+dt2*accl[0];
    vMiddle[1]=vInit[1]+dt2*accl[1];
    vMiddle[2]=vInit[2]+dt2*accl[2];

    //corrector

    //in the case when a symmetry has to be considered, transfer the particle position and velcoty accordinly
#if _AMR_SYMMETRY_MODE_ == _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_
    middleNode=PIC::Mesh::mesh->findTreeNode(xMiddle,startNode);

    // The force callback must receive the leaf that contains the predicted
    // midpoint.  `newNode` is still NULL here: it is assigned only after the
    // corrected final position is computed below.  Passing `newNode` caused
    // charged-particle callbacks that inspect block/coupler data to dereference
    // NULL, even though `middleNode` had been found successfully.  Also reject
    // a midpoint outside the finite mesh before asking any force model to use
    // its node; this preserves the mover's existing domain-loss status.
    if (middleNode==NULL) {
      PIC::ParticleEvents::RecordDomainExit(ptr,startNode,xMiddle,vMiddle);
      PIC::ParticleBuffer::DeleteParticle(ptr);
      return _PARTICLE_LEFT_THE_DOMAIN_;
    }

    _PIC_PARTICLE_MOVER__TOTAL_PARTICLE_ACCELERATION_(accl,spec,ptr,xMiddle,vMiddle,middleNode);
#elif _AMR_SYMMETRY_MODE_ == _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_
    exit(__LINE__,__FILE__,"not implemented");
#else
    exit(__LINE__,__FILE__,"Error: the option is not recognized");
#endif

    //Check if the newNode has cut cells
#if _INTERNAL_BOUNDARY_MODE_ ==  _INTERNAL_BOUNDARY_MODE_ON_
    if (middleNode->InternalBoundaryDescriptorList!=NULL) {
      PIC::ParticleBuffer::SetV(vInit,ParticleData);
      PIC::ParticleBuffer::SetX(xInit,ParticleData);

      return UniformWeight_UniformTimeStep_noForce_TraceTrajectory(ptr,dt+dtLeft,startNode);
    }
#endif


    xFinal[0]=xInit[0]+dt*vMiddle[0];
    xFinal[1]=xInit[1]+dt*vMiddle[1];
    xFinal[2]=xInit[2]+dt*vMiddle[2];

    vFinal[0]=vInit[0]+dt*accl[0];
    vFinal[1]=vInit[1]+dt*accl[1];
    vFinal[2]=vInit[2]+dt*accl[2];

    //in the case when a symmetry has to be considered, transfer the particle position and velcoty accordinly
    switch(_AMR_SYMMETRY_MODE_) {
    case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
      newNode = PIC::Mesh::mesh->findTreeNode(xFinal, middleNode);
      break;
    case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
      exit(__LINE__, __FILE__, "not implemented");
      break;
    default:
      exit(__LINE__, __FILE__, "Error: the option is not recognized");
      break;
    }


    if (newNode==NULL) {
      //the particle left the computational domain
      PIC::ParticleEvents::RecordDomainExit(ptr,startNode,xFinal,vFinal);
      PIC::ParticleBuffer::DeleteParticle(ptr);
      return _PARTICLE_LEFT_THE_DOMAIN_;
    }

    //Check if the newNode has cut cells
#if _INTERNAL_BOUNDARY_MODE_ ==  _INTERNAL_BOUNDARY_MODE_ON_
    if (middleNode->InternalBoundaryDescriptorList!=NULL) {
      PIC::ParticleBuffer::SetV(vInit,ParticleData);
      PIC::ParticleBuffer::SetX(xInit,ParticleData);

      return UniformWeight_UniformTimeStep_noForce_TraceTrajectory(ptr,dt+dtLeft,startNode);
    }
#endif

    //prepare for the next pass of the loop
    startNode=newNode;
    memcpy(vInit,vFinal,3*sizeof(double));
    memcpy(xInit,xFinal,3*sizeof(double));
  }

  //finish the trajectory integration procedure
  PIC::Mesh::cDataBlockAMR *block;

  if ((LocalCellNumber=PIC::Mesh::mesh->FindCellIndex(xInit,i,j,k,newNode,false))==-1) exit(__LINE__,__FILE__,"Error: cannot find the cellwhere the particle is located");

  if ((block=startNode->block)==NULL) {
    exit(__LINE__,__FILE__,"Error: the block is empty. Most probably hte tiime step is too long");
  }

#if _PIC_MOVER__MPI_MULTITHREAD_ == _PIC_MODE_ON_
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  long int tempFirstCellParticle=atomic_exchange(block->tempParticleMovingListTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k),ptr);
  PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);

  if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
  long int tempFirstCellParticle,*tempFirstCellParticlePtr;

  tempFirstCellParticlePtr=block->tempParticleMovingListTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k);
  tempFirstCellParticle=(*tempFirstCellParticlePtr);

  PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);
  *tempFirstCellParticlePtr=ptr;

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable* ThreadTempParticleMovingData=block->GetTempParticleMovingListMultiThreadTable(omp_get_thread_num(),i,j,k);

  PIC::ParticleBuffer::SetNext(ThreadTempParticleMovingData->first,ParticleData);
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  if (ThreadTempParticleMovingData->last==-1) ThreadTempParticleMovingData->last=ptr;
  if (ThreadTempParticleMovingData->first!=-1) PIC::ParticleBuffer::SetPrev(ptr,ThreadTempParticleMovingData->first);
  ThreadTempParticleMovingData->first=ptr;
#else
#error The option is unknown
#endif

  PIC::ParticleBuffer::SetV(vInit,ParticleData);
  PIC::ParticleBuffer::SetX(xInit,ParticleData);

if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) { 
  cell=newNode->block->GetCenterNode(LocalCellNumber);

  if ((cell->Measure<=0.0)&&(newNode->Thread==PIC::Mesh::mesh->ThisThread)) {
    cout << "$PREFIX:" << __FILE__<< __LINE__ << endl;
    exit(__LINE__,__FILE__,"Error: the cell measure is not initialized");
  }
}

  return _PARTICLE_MOTION_FINISHED_;
}

//the number of calls of the cut-face boundary condition for one hit after which a particle that is still not sent
//out of the face is removed (a stochastic model may need several attempts; a deterministic one cannot do better)
static const int MaxCutFaceBoundaryConditionCalls=100;

//a particle whose velocity makes an angle below about 1e-15 with a face moves along it: it is not counted as moving into
//the face (it would enter it by less than 1e-15 of its path), and a boundary condition that leaves it so is accepted (a
//specular reflection of a velocity closer than about 1e-16 to the face is the same velocity to the last bit)
static const double GrazingCosine=1.0E-15;

int PIC::Mover::UniformWeight_UniformTimeStep_noForce_TraceTrajectory_BoundaryInjection_SecondOrder(long int ptr,double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode,bool FirstBoundaryFlag,CutCell::cTriangleFace *lastIntersectedTriangleFace) {
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *newNode=NULL,*middleNode=NULL;
  double dtMin=-1.0,dtTemp,dtMinInit2,dtMinInit;
  PIC::ParticleBuffer::byte *ParticleData;
  double vInit[3],xInit[3]={0.0,0.0,0.0},vMiddle[3],xMiddle[3],vFinal[3],xFinal[3],xminBlock[3],xmaxBlock[3];
  int idim,nface_dtMin=-1;
  //  int iNeibNode[3],neibNodeDirection;

  long int LocalCellNumber;
  int i,j,k,spec;

  PIC::Mesh::cDataCenterNode *cell;
  bool MovingTimeFinished=false;
  const double requestedFlightTime=dtTotal;
#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
  // As in the first-order tracer, clones are held outside all particle lists
  // until the original reaches the standard insertion epilogue.
  std::vector<long int> localTimeStepClones;
#endif
  double movingSurfacePosition[3]={0.0,0.0,0.0};
  double movingSurfaceNormal[3]={0.0,0.0,0.0};
  double movingSurfaceVelocity[3]={0.0,0.0,0.0};

  CutCell::cTriangleFace *lastIntersectedTriangleFace_LastCycle=NULL;

  //the descriptors of the internal surfaces
  cInternalBoundaryConditionsDescriptor *InternalBoundaryDescriptor,*InternalBoundaryDescriptor_dtMin=NULL,*lastInternalBoundaryDescriptor=NULL;
  CutCell::cTriangleFace *IntersectionFace=NULL;

  //the description of the boundaries of the block faces
  struct cExternalBoundaryFace {
    double norm[3];
    int nX0[3];
    double e0[3],e1[3],x0[3];
    double lE0,lE1;
  };

  static bool initExternalBoundaryFaceTable=false;

  static cExternalBoundaryFace ExternalBoundaryFaceTable[6]={
      {{-1.0,0.0,0.0}, {0,0,0}, {0,1,0},{0,0,1},{0,0,0}, 0.0,0.0}, {{1.0,0.0,0.0}, {1,0,0}, {0,1,0},{0,0,1},{0,0,0}, 0.0,0.0},
      {{0.0,-1.0,0.0}, {0,0,0}, {1,0,0},{0,0,1},{0,0,0}, 0.0,0.0}, {{0.0,1.0,0.0}, {0,1,0}, {1,0,0},{0,0,1},{0,0,0}, 0.0,0.0},
      {{0.0,0.0,-1.0}, {0,0,0}, {1,0,0},{0,1,0},{0,0,0}, 0.0,0.0}, {{0.0,0.0,1.0}, {0,0,1}, {1,0,0},{0,1,0},{0,0,0}, 0.0,0.0}
  };

  if (initExternalBoundaryFaceTable==false) {
    initExternalBoundaryFaceTable=true;

    //as in PIC::Mover::Init(): rootTree->xmin/xmax have _MESH_DIMENSION_ elements, the inactive coordinates are zero
    auto DomainLimit=[](int idim,bool MaxSide) {
      if (idim>=_MESH_DIMENSION_) return 0.0;
      return (MaxSide==true) ? PIC::Mesh::mesh->rootTree->xmax[idim] : PIC::Mesh::mesh->rootTree->xmin[idim];
    };

    for (int nface=0;nface<6;nface++) {
      double cE0=0.0,cE1=0.0;

      for (int idim=0;idim<3;idim++) {
        ExternalBoundaryFaceTable[nface].x0[idim]=DomainLimit(idim,ExternalBoundaryFaceTable[nface].nX0[idim]!=0);

        cE0+=pow(DomainLimit(idim,!(ExternalBoundaryFaceTable[nface].e0[idim]+ExternalBoundaryFaceTable[nface].nX0[idim]<0.5))-ExternalBoundaryFaceTable[nface].x0[idim],2);
        cE1+=pow(DomainLimit(idim,!(ExternalBoundaryFaceTable[nface].e1[idim]+ExternalBoundaryFaceTable[nface].nX0[idim]<0.5))-ExternalBoundaryFaceTable[nface].x0[idim],2);
      }

      ExternalBoundaryFaceTable[nface].lE0=sqrt(cE0);
      ExternalBoundaryFaceTable[nface].lE1=sqrt(cE1);
    }
  }

  // See the first-order mover above: the body-of-rotation switch is parsed
  // for all DIM profiles even though that physical boundary is three-
  // dimensional.  Keep its descriptor pointer outside the sphere branch.
  cInternalRotationBodyData *Nucleus;

  //spherical internal surface
#if DIM == 3
  cInternalSphericalData *Sphere;
#elif DIM == 2
  exit(__LINE__,__FILE__,"not yet");
#else
  cInternalSphere1DData *Sphere1D;
#endif

  double radiusSphere,*x0Sphere;
  double a,b,c,d,dx,dy,dz,sqrt_d,dt1;

  double *x0Nucleus,*lNucleus;
  double xmin,xmax,rSurface;

#define _UNDEFINED_MIN_DT_INTERSECTION_CODE_UTSNFTT_        0
#define _BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_       1
#define _INTERNAL_SPHERE_MIN_DT_INTERSECTION_CODE_UTSNFTT_  2
#define _BOUNDARY_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_    3
#define _MOVING_SURFACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_   4

  int ParticleIntersectionCode=_UNDEFINED_MIN_DT_INTERSECTION_CODE_UTSNFTT_;

  ParticleData=PIC::ParticleBuffer::GetParticleDataPointer(ptr);
  PIC::ParticleBuffer::GetV(vInit,ParticleData);
  PIC::ParticleBuffer::GetX(xInit,ParticleData);
  spec=PIC::ParticleBuffer::GetI(ParticleData);


  //=====================  DEBUG ==================
if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) { 

  if (PIC::ParticleBuffer::IsParticleAllocated(ParticleData)==false) {
    exit(__LINE__,__FILE__,"Error: an unallocated particle is intercepted");
  }

  switch (_AMR_SYMMETRY_MODE_) {
  case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
    if ((LocalCellNumber=PIC::Mesh::mesh->FindCellIndex(xInit,i,j,k,startNode,false))==-1) exit(__LINE__,__FILE__,"Error: cannot find the cellwhere the particle is located4");
    break;
  case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
  {
    double r[3]={0.0,0.0,0.0};

    r[0]=sqrt(xInit[0]*xInit[0]+xInit[1]*xInit[1]+xInit[2]*xInit[2]);
    if ((LocalCellNumber=PIC::Mesh::mesh->FindCellIndex(r,i,j,k,startNode,false))==-1) exit(__LINE__,__FILE__,"Error: cannot find the cellwhere the particle is located4");
  }
  break;
  default:
    exit(__LINE__,__FILE__,"Error: the option is nor defined");
  }


  cell=startNode->block->GetCenterNode(LocalCellNumber);


  if (cell->Measure<=0.0) {
    double  xmin[3],xmax[3];

    xmin[0]=startNode->xmin[0]+i*(startNode->xmax[0]-startNode->xmin[0])/_BLOCK_CELLS_X_;
    xmin[1]=startNode->xmin[1]+j*(startNode->xmax[1]-startNode->xmin[1])/_BLOCK_CELLS_Y_;
    xmin[2]=startNode->xmin[2]+k*(startNode->xmax[2]-startNode->xmin[2])/_BLOCK_CELLS_Z_;

    xmax[0]=startNode->xmin[0]+(i+1)*(startNode->xmax[0]-startNode->xmin[0])/_BLOCK_CELLS_X_;
    xmax[1]=startNode->xmin[1]+(j+1)*(startNode->xmax[1]-startNode->xmin[1])/_BLOCK_CELLS_Y_;
    xmax[2]=startNode->xmin[2]+(k+1)*(startNode->xmax[2]-startNode->xmin[2])/_BLOCK_CELLS_Z_;

    cell->Measure=CutCell::GetRemainedBlockVolume(xmin,xmax,PIC::Mesh::mesh->EPS,1.0E-2,CutCell::BoundaryTriangleFaces,CutCell::nBoundaryTriangleFaces,startNode->FirstTriangleCutFace);

  }

  if (cell->Measure<=0.0) {
    cout << "$PREFIX:" << __FILE__<< __LINE__ << endl;

    double  vol=-1,xmin[3],xmax[3],xmiddle[3];

    xmin[0]=startNode->xmin[0]+i*(startNode->xmax[0]-startNode->xmin[0])/_BLOCK_CELLS_X_;
    xmin[1]=startNode->xmin[1]+j*(startNode->xmax[1]-startNode->xmin[1])/_BLOCK_CELLS_Y_;
    xmin[2]=startNode->xmin[2]+k*(startNode->xmax[2]-startNode->xmin[2])/_BLOCK_CELLS_Z_;

    xmax[0]=startNode->xmin[0]+(i+1)*(startNode->xmax[0]-startNode->xmin[0])/_BLOCK_CELLS_X_;
    xmax[1]=startNode->xmin[1]+(j+1)*(startNode->xmax[1]-startNode->xmin[1])/_BLOCK_CELLS_Y_;
    xmax[2]=startNode->xmin[2]+(k+1)*(startNode->xmax[2]-startNode->xmin[2])/_BLOCK_CELLS_Z_;

    vol=CutCell::GetRemainedBlockVolume(xmin,xmax,PIC::Mesh::mesh->EPS,1.0E-2,CutCell::BoundaryTriangleFaces,CutCell::nBoundaryTriangleFaces,startNode->FirstTriangleCutFace);
    cout << "$PREFIX: recalculated volume: vol=" << vol << "(" << __FILE__ << "@" << __LINE__ << ")" << endl;
    cout << " xInit=" << xInit[0] << ", " << xInit[1] << ", " << xInit[2] << endl;

    if (CutCell::CheckPointInsideDomain(xInit,CutCell::BoundaryTriangleFaces,CutCell::nBoundaryTriangleFaces,false,0.0*PIC::Mesh::mesh->EPS)==false) {
      cout << "$PREFIX: xInit is outside of the domain (" << __FILE__ << "@" << __LINE__ << ")" << endl;
    }
    else {
      cout << "$PREFIX: xInit is inside of the domain (" << __FILE__ << "@" << __LINE__ << ")" << endl;
    }

    xmiddle[0]=startNode->xmin[0]+(i+0.5)*(startNode->xmax[0]-startNode->xmin[0])/_BLOCK_CELLS_X_;
    xmiddle[1]=startNode->xmin[1]+(j+0.5)*(startNode->xmax[1]-startNode->xmin[1])/_BLOCK_CELLS_Y_;
    xmiddle[2]=startNode->xmin[2]+(k+0.5)*(startNode->xmax[2]-startNode->xmin[2])/_BLOCK_CELLS_Z_;

    cout << " xMiddle=" << xmiddle[0] << ", " << xmiddle[1] << ", " << xmiddle[2] << endl;

    if (CutCell::CheckPointInsideDomain(xmiddle,CutCell::BoundaryTriangleFaces,CutCell::nBoundaryTriangleFaces,false,0.0*PIC::Mesh::mesh->EPS)==false) {
      cout << "$PREFIX: middle point of the cell is outside of the domain (" << __FILE__ << "@" << __LINE__ << ")" << endl;
    }
    else {
      cout << "$PREFIX: middle point of the cell is inside of the domain (" << __FILE__ << "@" << __LINE__ << ")" << endl;
    }

    for (int ii=0;ii<2;ii++) for (int jj=0;jj<2;jj++) for (int kk=0;kk<2;kk++) {
      double t[3];

      t[0]=(ii==0) ? xmin[0] : xmax[0];
      t[1]=(jj==0) ? xmin[1] : xmax[1];
      t[2]=(kk==0) ? xmin[2] : xmax[2];

      cout << "node (" << ii << "," << jj << "," << kk << ") x=" << t[0] << ", " << t[1] << ", " << t[2] << ": ";

      if (CutCell::CheckPointInsideDomain(t,CutCell::BoundaryTriangleFaces,CutCell::nBoundaryTriangleFaces,false,0.0*PIC::Mesh::mesh->EPS)==false) {
        cout << "Outside of the domain (" << __FILE__ << "@" << __LINE__ << ")" << endl;
      }
      else {
        cout << "Inside the domain (" << __FILE__ << "@" << __LINE__ << ")" << endl;
      }

    }

    exit(__LINE__,__FILE__,"Error: the cell measure is not initialized");
  }
}

  static long int nCall=0;
  nCall++;

  int nLoopCycle=0;

  while (MovingTimeFinished==false) {
    MovingLoop:

    nLoopCycle++;

    if (nLoopCycle>100) {
      //there is a problem with the particles: remove the particle
      if (_PIC_MOVER__UNKNOWN_ERROR_IN_PARTICLE_MOTION__STOP_EXECUTION_ == _PIC_MODE_OFF_) {
        double Rate;

        Rate=startNode->block->GetLocalParticleWeight(spec)*PIC::ParticleBuffer::GetIndividualStatWeightCorrection(ptr)/
            startNode->block->GetLocalTimeStep(spec);

        PIC::Mover::Sampling::Errors::AddRemovedParticleData(Rate,spec,__LINE__,__FILE__);
        PIC::ParticleEvents::RecordParticle(PIC::ParticleEvents::NumericalRemoval,ptr,startNode,__LINE__);

        //remove the particle
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      }
    }

if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) { 
    //check the consistency of the particle mover
    int iTemp,jTemp,kTemp;

    switch (_AMR_SYMMETRY_MODE_) {
    case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
      if (PIC::Mesh::mesh->FindCellIndex(xInit,iTemp,jTemp,kTemp,startNode,false)==-1) {
        exit(__LINE__,__FILE__,"Error: the cell is not found");
      }
      break;
    case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
    {
      double r[3]={0.0,0.0,0.0};

      r[0]=sqrt(xInit[0]*xInit[0]+xInit[1]*xInit[1]+xInit[2]*xInit[2]);
      if (PIC::Mesh::mesh->FindCellIndex(r,iTemp,jTemp,kTemp,startNode,false)==-1) {
        exit(__LINE__,__FILE__,"Error: the cell is not found");
      }
    }
    break;
    default:
      exit(__LINE__,__FILE__,"Error: the option is nor defined");
    }

    if (startNode->block==NULL) exit(__LINE__,__FILE__,"Error: the block is not initialized");
}
    //===================== END DEBUG ==================


    memcpy(xminBlock,startNode->xmin,DIM*sizeof(double));
    memcpy(xmaxBlock,startNode->xmax,DIM*sizeof(double));

    MovingTimeFinished=true;
    dtMin=dtTotal;
    InternalBoundaryDescriptor_dtMin=NULL;
    ParticleIntersectionCode=_UNDEFINED_MIN_DT_INTERSECTION_CODE_UTSNFTT_;

    double acclInit[3]={0.0,0.0,0.0},acclMiddle[3]={0.0,0.0,0.0},vv;
#if _PIC_PARTICLE_MOVER__FORCE_INTEGRTAION_MODE_ == _PIC_PARTICLE_MOVER__FORCE_INTEGRTAION_MODE__ON_

    _PIC_PARTICLE_MOVER__TOTAL_PARTICLE_ACCELERATION_(acclInit,spec,ptr,xInit,vInit,startNode);

    a=sqrt(acclInit[0]*acclInit[0]+acclInit[1]*acclInit[1]+acclInit[2]*acclInit[2]);
    vv=sqrt(vInit[0]*vInit[0]+vInit[1]*vInit[1]+vInit[2]*vInit[2]);
    if (a*dtMin>2.0*vv) dtMin=2.0*vv/a;
#endif


    //Integrate the equations of motion
    //predictor
    dtMinInit=dtMin;
    dtMinInit2=dtMinInit/2.0;
    xMiddle[0]=xInit[0]+dtMinInit2*vInit[0];
    xMiddle[1]=xInit[1]+dtMinInit2*vInit[1];
    xMiddle[2]=xInit[2]+dtMinInit2*vInit[2];

    vMiddle[0]=vInit[0]+dtMinInit2*acclInit[0];
    vMiddle[1]=vInit[1]+dtMinInit2*acclInit[1];
    vMiddle[2]=vInit[2]+dtMinInit2*acclInit[2];

    //corrector
    //in the case when a symmetry has to be considered, transfer the particle position and velcoty accordinly
#if _AMR_SYMMETRY_MODE_ == _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_
    middleNode=PIC::Mesh::mesh->findTreeNode(xMiddle,startNode);

    if (middleNode==NULL) {
      //the particle left the computational domain
      int code=_PARTICLE_DELETED_ON_THE_FACE_;
      double dtIntersection=-1.0;

#if _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ == _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__DELETE_
      //particle deletion code is already set -> do nothing
#else

      int idim,nface,nIntersectionFace=-1;
      double cx,cv,r0[3],dt;

      for (nface=0;nface<6;nface++) {
        for (idim=0,cx=0.0,cv=0.0;idim<3;idim++) {
          r0[idim]=xInit[idim]-ExternalBoundaryFaceTable[nface].x0[idim];
          cx+=r0[idim]*ExternalBoundaryFaceTable[nface].norm[idim];
          cv+=vInit[idim]*ExternalBoundaryFaceTable[nface].norm[idim];
        }

        if (cv>0.0) {
          dt=-cx/cv;

          if ( ((dtIntersection<0.0)||(dt<dtIntersection)) && (dt>0.0) ) {
            double cE0=0.0,cE1=0.0;

            for (idim=0;idim<3;idim++) {
              c=r0[idim]+dt*vInit[idim];

              cE0+=c*ExternalBoundaryFaceTable[nface].e0[idim],cE1+=c*ExternalBoundaryFaceTable[nface].e1[idim];
            }

            if ((cE0<-PIC::Mesh::mesh->EPS)||(cE0>ExternalBoundaryFaceTable[nface].lE0+PIC::Mesh::mesh->EPS) || (cE1<-PIC::Mesh::mesh->EPS)||(cE1>ExternalBoundaryFaceTable[nface].lE1+PIC::Mesh::mesh->EPS)) continue;

            nIntersectionFace=nface,dtIntersection=dt;
          }
        }
      }

      if (nIntersectionFace==-1) exit(__LINE__,__FILE__,"Error: cannot find the face of the intersection");

      for (idim=0;idim<3;idim++) {
        xInit[idim]+=dtIntersection*vInit[idim]-ExternalBoundaryFaceTable[nIntersectionFace].norm[idim]*PIC::Mesh::mesh->EPS;
        vInit[idim]+=dtIntersection*acclInit[idim];
      } 

      startNode=PIC::Mesh::mesh->findTreeNode(xInit,startNode);

      if (startNode==NULL) {
        //the partcle is outside of the domain -> correct particle location and determine the newNode;
        double xmin[3],xmax[3];
        int ii;

        memcpy(xmin,PIC::Mesh::mesh->xGlobalMin,3*sizeof(double));
        memcpy(xmax,PIC::Mesh::mesh->xGlobalMax,3*sizeof(double));

        for (ii=0;ii<3;ii++) {
          if (xmin[ii]>=xInit[ii]) xInit[ii]=xmin[ii]+PIC::Mesh::mesh->EPS;                         
          if (xmax[ii]<=xInit[ii]) xInit[ii]=xmax[ii]-PIC::Mesh::mesh->EPS;
        }

        startNode=PIC::Mesh::mesh->findTreeNode(xInit,startNode);
        if (startNode==NULL) exit(__LINE__,__FILE__,"Error: cannot find the node");
      }

      //call the function that process particles that leaved the coputational domain
#if _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ == _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__USER_FUNCTION_
      code=ProcessOutsideDomainParticles(ptr,xInit,vInit,nIntersectionFace,startNode);

#elif _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ == _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__PERIODIC_CONDITION_
      exit(_LINE__,__FILE__,"Error: not implemented");
#elif _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ == _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__SPECULAR_REFLECTION_
      //reflect the particle back into the domain
      {
        double c=0.0;
        for (int idim=0;idim<3;idim++) c+=ExternalBoundaryFaceTable[nIntersectionFace].norm[idim]*vInit[idim];
        for (int idim=0;idim<3;idim++) vInit[idim]-=2.0*c*ExternalBoundaryFaceTable[nIntersectionFace].norm[idim];
      }

      code=_PARTICLE_REJECTED_ON_THE_FACE_;
#else  //_PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_
      exit(__LINE__,__FILE__,"Error: the option is unknown");
#endif //_PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_


      memcpy(vFinal,vInit,3*sizeof(double));
      memcpy(xFinal,xInit,3*sizeof(double));
#endif  // _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ == _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__DELETE_

      switch (code) {
      case _PARTICLE_DELETED_ON_THE_FACE_:
        PIC::ParticleEvents::RecordDomainExit(ptr,startNode,xInit,vInit);
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      case _PARTICLE_REJECTED_ON_THE_FACE_:
        dtMin=dtIntersection;
        dtTotal-=dtMin;
        newNode=startNode;
        MovingTimeFinished=false;

        goto ProcessPhotoChemistry;
      default:
        exit(__LINE__,__FILE__,"Error: not implemented");
      }
    }

    _PIC_PARTICLE_MOVER__TOTAL_PARTICLE_ACCELERATION_(acclMiddle,spec,ptr,xMiddle,vMiddle,middleNode);
#elif _AMR_SYMMETRY_MODE_ == _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_
    {
      // DIM1 stores radius in the AMR tree while particle position and
      // velocity remain three-component Cartesian vectors.  Locate the
      // predictor midpoint using its radius and evaluate acceleration with
      // the original Cartesian state.  A face-resolved step reaches at most
      // the allocated neighbor in the single-face regression cases.
      double radialMiddle[3]={
          std::sqrt(xMiddle[0]*xMiddle[0]+xMiddle[1]*xMiddle[1]+
              xMiddle[2]*xMiddle[2]),0.0,0.0};
      middleNode=PIC::Mesh::mesh->findTreeNode(radialMiddle,startNode);
      if (middleNode==NULL || middleNode->block==NULL)
        exit(__LINE__,__FILE__,
            "second-order spherical predictor midpoint is outside the allocated mesh");

      _PIC_PARTICLE_MOVER__TOTAL_PARTICLE_ACCELERATION_(
          acclMiddle,spec,ptr,xMiddle,vMiddle,middleNode);
    }
#else
    exit(__LINE__,__FILE__,"Error: the option is not recognized");
#endif




    // Calculate the time of flight to the nearest block face.  Legacy
    // second-order builds may skip this work and locate only the final block.
    // Local-timestep flux resampling cannot: it must stop at every interface
    // before changing timestep or statistical multiplicity.
#if (_PIC__PARTICLE_MOVER__CHECK_BLOCK_FACE_INTERSECTION__MODE_ == _PIC_MODE_ON_) || \
    (_PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_)

#if DIM == 1

    switch(_AMR_SYMMETRY_MODE_) {
    case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
      if (fabs(vMiddle[0])>0.0) {
        dtTemp=(xminBlock[0]-xInit[0])/vMiddle[0];
        if ((0.0<dtTemp)&&(dtTemp<dtMin)) dtMin=dtTemp,nface_dtMin=0,ParticleIntersectionCode=_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,MovingTimeFinished=false;

        dtTemp=(xmaxBlock[0]-xInit[0])/vMiddle[0];
        if ((0.0<dtTemp)&&(dtTemp<dtMin)) dtMin=dtTemp,nface_dtMin=1,ParticleIntersectionCode=_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,MovingTimeFinished=false;
      }
      break;
    case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
      // The midpoint velocity defines the second-order trajectory segment.
      // Recompute the radial quadratic for each face and retain the full
      // Cartesian position so inward and transverse paths are symmetric.
      if (GetFirstPositiveSphereIntersection(xInit,vMiddle,xminBlock[0],
              dtMin,dtTemp))
        dtMin=dtTemp,nface_dtMin=0,
        ParticleIntersectionCode=_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,
        MovingTimeFinished=false;

      if (GetFirstPositiveSphereIntersection(xInit,vMiddle,xmaxBlock[0],
              dtMin,dtTemp))
        dtMin=dtTemp,nface_dtMin=1,
        ParticleIntersectionCode=_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,
        MovingTimeFinished=false;
      break;
    default: 
      exit(__LINE__,__FILE__,"Error: the option is not recognized");
    }

#elif DIM == 2
    exit(__LINE__,__FILE__,"not implemented");
#elif DIM == 3

    for (idim=0;idim<DIM;idim++) if (fabs(vMiddle[idim])>0.0) {
      //nface=0,2,4
      dtTemp=(xminBlock[idim]-xInit[idim])/vMiddle[idim];
      if ((0.0<dtTemp)&&(dtTemp<dtMin)) dtMin=dtTemp,ParticleIntersectionCode=_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,MovingTimeFinished=false;

      //nface=1,3,5
      dtTemp=(xmaxBlock[idim]-xInit[idim])/vMiddle[idim];
      if ((0.0<dtTemp)&&(dtTemp<dtMin)) dtMin=dtTemp,ParticleIntersectionCode=_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,MovingTimeFinished=false;
    }

#else
    exit(__LINE__,__FILE__,"Error: unknown value of DIM");
#endif
#endif


    //Calculate the time of flight to the nearest internal surface
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
    if (FirstBoundaryFlag==false) for (InternalBoundaryDescriptor=startNode->InternalBoundaryDescriptorList;InternalBoundaryDescriptor!=NULL;InternalBoundaryDescriptor=InternalBoundaryDescriptor->nextInternalBCelement) {
      if (InternalBoundaryDescriptor==lastInternalBoundaryDescriptor) continue;

      switch (InternalBoundaryDescriptor->BondaryType) {
      case _INTERNAL_BOUNDARY_TYPE_SPHERE_: case _INTERNAL_BOUNDARY_TYPE_1D_SPHERE_:

#if DIM == 3
        Sphere=(cInternalSphericalData*)(InternalBoundaryDescriptor->BoundaryElement);
        Sphere->GetSphereGeometricalParameters(x0Sphere,radiusSphere);
#elif DIM == 2
        exit(__LINE__,__FILE__,"not implemented");
#else
        Sphere1D=(cInternalSphere1DData*)(InternalBoundaryDescriptor->BoundaryElement);
        Sphere1D->GetSphereGeometricalParameters(x0Sphere,radiusSphere);
#endif

        dx=xInit[0]-x0Sphere[0],dy=xInit[1]-x0Sphere[1],dz=xInit[2]-x0Sphere[2];
        a=vInit[0]*vInit[0]+vInit[1]*vInit[1]+vInit[2]*vInit[2];
        b=2.0*(vInit[0]*dx+vInit[1]*dy+vInit[2]*dz);
        c=dx*dx+dy*dy+dz*dz-radiusSphere*radiusSphere;

        if (c<0.0) {
          //the particle is inside the sphese
          //1. project the particle on the surface of the spehre
          //2. apply boundary conditions

          double l=0.0;
          int code;

          l=sqrt(dx*dx+dy*dy+dz*dz);
          l=(radiusSphere+PIC::Mesh::mesh->EPS)/l;

          xInit[0]=x0Sphere[0]+l*dx;
          xInit[1]=x0Sphere[1]+l*dy;
          xInit[2]=x0Sphere[2]+l*dz;
          startNode=PIC::Mesh::mesh->findTreeNode(xInit,startNode);

          FirstBoundaryFlag=true;
#if DIM == 3
          code=Sphere->ParticleSphereInteraction(spec,ptr,xInit,vInit,dtTotal,(void*)startNode,InternalBoundaryDescriptor->BoundaryElement);
#elif DIM == 2
          exit(__LINE__,__FILE__,"not implemented");
#else
          code=Sphere1D->ParticleSphereInteraction(spec,ptr,xInit,vInit,dtTotal,(void*)startNode,InternalBoundaryDescriptor->BoundaryElement);
#endif

          if (code==_PARTICLE_DELETED_ON_THE_FACE_) {
            PIC::ParticleBuffer::DeleteParticle(ptr);
            return _PARTICLE_LEFT_THE_DOMAIN_;
          }

          goto MovingLoop;
        }

        d=b*b-4.0*a*c;

        if (d<0.0) {
          if (4.0*a*pow(PIC::Mesh::mesh->EPS,2)>-d) d=0.0; //equvalent to |EPS/particle speed| > sqrt(|d|)/(2a) -> the particle is within the distance of EPS from the surface's boundary
          else continue;
        }

        if (b<0.0) a*=-1.0,b*=-1.0,c*=-1.0;

        sqrt_d=sqrt(d);
        dtTemp=-(b+sqrt_d)/(2.0*a);

        dt1=-2.0*c/(b+sqrt_d);
        if ((dtTemp<0.0)||((dt1>0.0)&&(dt1<dtTemp))) {
          dtTemp=dt1;
        }

        if ((0.0<dtTemp)&&(dtTemp<dtMin)) {
          dtMin=dtTemp,InternalBoundaryDescriptor_dtMin=InternalBoundaryDescriptor;
          ParticleIntersectionCode=_INTERNAL_SPHERE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,MovingTimeFinished=false;
        }

        break;
      case _INTERNAL_BOUNDARY_TYPE_BODY_OF_ROTATION_:
        Nucleus=(cInternalRotationBodyData*)(InternalBoundaryDescriptor->BoundaryElement);
        Nucleus->GetSphereGeometricalParameters(x0Nucleus,lNucleus,xmin,xmax);

        exit(__LINE__,__FILE__,"calculation of the time of flight is not implemented");


        Nucleus->SurfaceCurve(rSurface,xInit[0]);

        if(xmin<=xInit[0] && xmax>=xInit[0] && rSurface>sqrt(xInit[1]*xInit[1]+xInit[2]*xInit[2])) {
          //the particle is inside the nucleus
          PIC::ParticleBuffer::DeleteParticle(ptr);
          return _PARTICLE_LEFT_THE_DOMAIN_;
        }

        break;
      case _INTERNAL_BOUNDARY_TYPE_NASTRAN_SURFACE_:
        //do nothing
        break;
      default:
        exit(__LINE__,__FILE__,"Error: undetermined internal boundary type");
      }
    }
#endif

    //check intersection of the particle trajectory with the cut-faces
    //    cTriangleFace *IntersectionFace=NULL;

    double xLocalIntersectionFace[2],xIntersectionFace[3];

    ////////////////
    lastIntersectedTriangleFace_LastCycle=lastIntersectedTriangleFace;

    if ((startNode->FirstTriangleCutFace!=NULL)||(startNode->neibCutFaceListDescriptorList!=NULL)) {
      CutCell::cTriangleFaceDescriptor *t;
      CutCell::cTriangleFace *TriangleFace;
      double TimeOfFlight;
      double xLocalIntersection[2],xIntersection[3];

      if (CutCell::nBoundaryTriangleFaces>0) PIC::Mesh::IrregularSurface::CutFaceAccessCounter::IncrementCounter();

      for (int ipass=0;ipass<2;ipass++)  {
        cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>::cCutFaceListDescriptor* D;
        cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>::cCutFaceListDescriptor descTemp;

        switch (ipass) {
        case 0:
          //create a temporary descriptor such that case ipass==0 and ipass==1 are processed with the same procedure
          descTemp.next=NULL;
          descTemp.node=startNode;
          descTemp.FirstTriangleCutFace=startNode->FirstTriangleCutFace;
          D=&descTemp;
          break;
        case 1:
          D=startNode->neibCutFaceListDescriptorList;
          break;
        }

        for (;D!=NULL;D=D->next) for (t=D->FirstTriangleCutFace;t!=NULL;t=t->next) if ((TriangleFace=t->TriangleFace)!=lastIntersectedTriangleFace) {
          if (PIC::Mesh::IrregularSurface::CutFaceAccessCounter::IsFirstAccecssWithAccessCounterUpdate(TriangleFace)==true) {
            if (TriangleFace->RayIntersection(xInit,vInit,TimeOfFlight,xLocalIntersection,xIntersection,PIC::Mesh::mesh->EPS)==true) {
              //A face counts only when the particle moves into it (v.n<0), and also at TimeOfFlight=0: a particle that
              //starts on the surface and moves into the body is reflected at once.  With TimeOfFlight>0 it crossed the
              //surface undetected; a face the particle leaves was reported as a hit (cut-surface mover test).
              if ((TimeOfFlight<dtMin)&&(TimeOfFlight>=0.0)&&(Vector3D::DotProduct(vInit,TriangleFace->ExternalNormal)<-GrazingCosine*Vector3D::Length(vInit))) {

                //the intersection location has to be on the positive side of the previously intersected face
                bool FaceIntersectionAccetanceFlag=true;

                if (FaceIntersectionAccetanceFlag==true) {
                  dtMin=TimeOfFlight;
                  IntersectionFace=t->TriangleFace;

                  memcpy(xLocalIntersectionFace,xLocalIntersection,2*sizeof(double));
                  memcpy(xIntersectionFace,xIntersection,3*sizeof(double));


                  ParticleIntersectionCode=_BOUNDARY_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,MovingTimeFinished=false;
                }
              }
            }

          }
        }
      }
    }

    //The search above tests the faces listed for the start block (and the copies of its neighbors' lists), but the
    //step can cross other blocks: without the block-face limit (_PIC__PARTICLE_MOVER__CHECK_BLOCK_FACE_INTERSECTION__MODE_)
    //it crosses several of them.  A face crossed in another block was not seen, and the particle moved into the body
    //(cut-surface mover test: fast particles).  The earliest crossing of the step over the faces of every block it
    //crosses (PIC::Mover::CutSurface::FindFirstCrossing) replaces the result above only when it is earlier, so that the
    //result above, and its numbers, are kept wherever it was right.
    if ((CutCell::nBoundaryTriangleFaces>0)&&(dtMin>0.0)) {
      const double D[3]={vInit[0]*dtMin,vInit[1]*dtMin,vInit[2]*dtMin};
      double t;
      CutCell::cTriangleFace *face=PIC::Mover::CutSurface::FindFirstCrossing(xInit,D,startNode,lastIntersectedTriangleFace,t);

      if ((face!=NULL)&&(face!=lastIntersectedTriangleFace)&&(Vector3D::DotProduct(vInit,face->ExternalNormal)<-GrazingCosine*Vector3D::Length(vInit))) {
        bool replace;

        if (ParticleIntersectionCode==_BOUNDARY_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_) {
          //the search above found a face: keep it unless another face is crossed clearly before it
          replace=(face!=IntersectionFace)&&(t<1.0-1.0E-9);
        }
        else replace=true;

        if (replace) {
          dtMin*=t;
          IntersectionFace=face;
          for (int idim=0;idim<3;idim++) xIntersectionFace[idim]=xInit[idim]+dtMin*vInit[idim];
          face->GetProjectedLocalCoordinates(xLocalIntersectionFace,xIntersectionFace);
          ParticleIntersectionCode=_BOUNDARY_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_,MovingTimeFinished=false;
        }
      }
    }

    // A moving surface cannot be represented by the static cut-cell lists.
    // Ask the application for the earliest intersection only after all other
    // candidates have limited dtMin; this preserves block/cut-face ordering
    // and bounds the root search to the actual segment that the mover will
    // integrate.  The callback is optional and has no effect on existing
    // applications.
    if (FindMovingSurfaceIntersection!=NULL) {
      double movingHitTime=dtMin;
      if (FindMovingSurfaceIntersection(ptr,xInit,vInit,acclInit,
              requestedFlightTime-dtTotal,dtMin,movingHitTime,
              movingSurfacePosition,movingSurfaceNormal,
              movingSurfaceVelocity)) {
        if (!(movingHitTime>0.0) || movingHitTime>dtMin)
          exit(__LINE__,__FILE__,
              "moving-surface callback returned an invalid hit time");
        dtMin=movingHitTime;
        ParticleIntersectionCode=
            _MOVING_SURFACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_;
        MovingTimeFinished=false;
      }
    }

    //adjust the particle moving time
    dtTotal-=dtMin;

    if (ParticleIntersectionCode!=_BOUNDARY_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_) lastIntersectedTriangleFace=NULL;

    //advance the particle's position and velocity
    //interaction with the faces of the block and internal surfaces


    if (ParticleIntersectionCode==
        _MOVING_SURFACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_) {
      if (ProcessMovingSurfaceIntersection==NULL)
        exit(__LINE__,__FILE__,
            "moving-surface finder installed without interaction callback");
      for (int dimension=0;dimension<3;++dimension) {
        xFinal[dimension]=movingSurfacePosition[dimension];
        vFinal[dimension]=vInit[dimension]+dtMin*acclInit[dimension];
      }
      // Recompute the midpoint at the SHORTENED collision interval. Using
      // the original full-segment midpoint or initial acceleration alone
      // would lower the incoming velocity update to first order at terrain.
#if _PIC_PARTICLE_MOVER__FORCE_INTEGRTAION_MODE_ == _PIC_PARTICLE_MOVER__FORCE_INTEGRTAION_MODE__ON_
      double collisionMidX[3],collisionMidV[3],collisionMidA[3];
      for (int dimension=0;dimension<3;++dimension) {
        collisionMidX[dimension]=xInit[dimension]+0.5*dtMin*vInit[dimension];
        collisionMidV[dimension]=vInit[dimension]+0.5*dtMin*acclInit[dimension];
      }
      auto* collisionMidNode=PIC::Mesh::mesh->findTreeNode(collisionMidX,startNode);
      if (collisionMidNode==NULL)
        exit(__LINE__,__FILE__,"moving collision midpoint lies outside the AMR domain");
      _PIC_PARTICLE_MOVER__TOTAL_PARTICLE_ACCELERATION_(collisionMidA,spec,ptr,
          collisionMidX,collisionMidV,collisionMidNode);
      for (int dimension=0;dimension<3;++dimension)
        vFinal[dimension]=vInit[dimension]+dtMin*collisionMidA[dimension];
#endif
      newNode=PIC::Mesh::mesh->findTreeNode(xFinal,startNode);
      if (newNode==NULL)
        exit(__LINE__,__FILE__,
            "moving-surface intersection lies outside the AMPS mesh");
      const int code=ProcessMovingSurfaceIntersection(ptr,xFinal,vFinal,
          movingSurfaceNormal,movingSurfaceVelocity,newNode);
      if (code==_PARTICLE_DELETED_ON_THE_FACE_) {
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      }
      if (code!=_PARTICLE_REJECTED_ON_THE_FACE_)
        exit(__LINE__,__FILE__,
            "moving-surface interaction returned an unsupported status");
      double relativeOutwardSpeed=0.0;
      for (int dimension=0;dimension<3;++dimension)
        relativeOutwardSpeed+=(vFinal[dimension]-
            movingSurfaceVelocity[dimension])*movingSurfaceNormal[dimension];
      if (!(relativeOutwardSpeed>0.0))
        exit(__LINE__,__FILE__,
            "moving-surface re-emission velocity is not outward relative to "
            "the local facet");
      // Move the emitted particle outside by the mesh geometric tolerance so
      // the next segment cannot rediscover the same root at t=0.
      const double offset=std::max(1.0e-6,10.0*PIC::Mesh::mesh->EPS);
      for (int dimension=0;dimension<3;++dimension)
        xFinal[dimension]+=offset*movingSurfaceNormal[dimension];
      newNode=PIC::Mesh::mesh->findTreeNode(xFinal,newNode);
      if (newNode==NULL)
        exit(__LINE__,__FILE__,
            "moving-surface emission offset lies outside the AMPS mesh");
      lastIntersectedTriangleFace=NULL;
    }
    else if (ParticleIntersectionCode==_BOUNDARY_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_) {

      const double xLocalEPS=1.0E-5;

      //relalculate the point of intersection using the localcoordinates of th intersection
      int idim;

      for (idim=0;idim<2;idim++) {
        if (xLocalIntersectionFace[idim]<xLocalEPS) xLocalIntersectionFace[idim]=xLocalEPS;
        if (xLocalIntersectionFace[idim]>1.0-xLocalEPS) xLocalIntersectionFace[idim]=1.0-xLocalEPS;
      }

      if (xLocalIntersectionFace[0]+xLocalIntersectionFace[1]>1.0-xLocalEPS) {
        double c=(1.0-xLocalEPS)/(xLocalIntersectionFace[0]+xLocalIntersectionFace[1]);

        xLocalIntersectionFace[0]*=c;
        xLocalIntersectionFace[1]*=c;
      }


      //update velocity and location of a particle
      for (idim=0;idim<3;idim++) {
        xFinal[idim]=IntersectionFace->x0Face[idim]+xLocalIntersectionFace[0]*IntersectionFace->e0[idim]+
            xLocalIntersectionFace[1]*IntersectionFace->e1[idim];

        vFinal[idim]=vInit[idim]+dtMin*acclInit[idim];
      }


      //apply boundary condition procedure
      int code;

      newNode=PIC::Mesh::mesh->findTreeNode(xFinal,startNode);

      int nBoundaryConditionCalls=0;

      do {
        code=(ProcessTriangleCutFaceIntersection!=NULL) ? ProcessTriangleCutFaceIntersection(ptr,xFinal,vFinal,IntersectionFace,newNode) : _PARTICLE_DELETED_ON_THE_FACE_;

        if (code==_PARTICLE_DELETED_ON_THE_FACE_) {
          PIC::ParticleBuffer::DeleteParticle(ptr);
          return _PARTICLE_LEFT_THE_DOMAIN_;
        }

        //a boundary condition that does not send the particle out of the face is not repeated without end
        if (++nBoundaryConditionCalls>=MaxCutFaceBoundaryConditionCalls) {
          PIC::ParticleEvents::RecordParticle(PIC::ParticleEvents::NumericalRemoval,ptr,startNode,__LINE__);
          PIC::ParticleBuffer::DeleteParticle(ptr);
          return _PARTICLE_LEFT_THE_DOMAIN_;
        }
      }
      while (vFinal[0]*IntersectionFace->ExternalNormal[0]+vFinal[1]*IntersectionFace->ExternalNormal[1]+vFinal[2]*IntersectionFace->ExternalNormal[2]<-GrazingCosine*Vector3D::Length(vFinal));

      //save the face of the intersection
      lastIntersectedTriangleFace=IntersectionFace;
    }
    else if (false) { //(ParticleIntersectionCode==_BOUNDARY_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_) {
      /*      xFinal[0]=xInit[0]+dtMin*vInit[0]+PIC::Mesh::mesh->EPS*IntersectionFace->ExternalNormal[0];
      xFinal[1]=xInit[1]+dtMin*vInit[1]+PIC::Mesh::mesh->EPS*IntersectionFace->ExternalNormal[1];
      xFinal[2]=xInit[2]+dtMin*vInit[2]+PIC::Mesh::mesh->EPS*IntersectionFace->ExternalNormal[2];*/

      //      if (dtTotal==0.0) dtTotal=1.0E-7*dtMin; //make sure that the particle doe not stay on the boundary face at the end of the motion

      //adjust 'dtMin' such that the
      double x0Face[3],FaceNorm[3];
      bool ExitFlag=true;
      int code;

      memcpy(x0Face,IntersectionFace->x0Face,3*sizeof(double));
      memcpy(FaceNorm,IntersectionFace->ExternalNormal,3*sizeof(double));

      double r0=(xInit[0]-x0Face[0])*FaceNorm[0] + (xInit[1]-x0Face[1])*FaceNorm[1] + (xInit[2]-x0Face[2])*FaceNorm[2];

      if (r0>PIC::Mesh::mesh->EPS) {
        do {
          ExitFlag=true;

          xFinal[0]=xInit[0]+dtMin*vInit[0];
          xFinal[1]=xInit[1]+dtMin*vInit[1];
          xFinal[2]=xInit[2]+dtMin*vInit[2];

          if ( ((xFinal[0]-x0Face[0])*FaceNorm[0] + (xFinal[1]-x0Face[1])*FaceNorm[1] + (xFinal[2]-x0Face[2])*FaceNorm[2]) < PIC::Mesh::mesh->EPS) {
            dtMin*=(1.0-1.0E-3);
            ExitFlag=false;
          }
        }
        while (ExitFlag==false);

      }
      else if (r0<0.0) {

        //===============================================
        //the point is behind the face, which means that it is probably inside the body =>
        //find the face that is closes to the point than move the point to the face and apply the boundary conditions
        CutCell::cTriangleFaceDescriptor *t;
        double minTimeOfFlight=-1.0,TimeOfFlight;
        CutCell::cTriangleFace *ClosestFace=NULL;

        for (t=startNode->FirstTriangleCutFace;t!=NULL;t=t->next) {
          if (t->TriangleFace->RayIntersection(xInit,t->TriangleFace->ExternalNormal,TimeOfFlight,0.0)==true) {
            if ((minTimeOfFlight<0.0)||(TimeOfFlight<minTimeOfFlight)) {
              minTimeOfFlight=TimeOfFlight;

              ClosestFace=t->TriangleFace;
            }
          }
        }

        if (ClosestFace==NULL) {
          //cannot find the intersection face in the current block ->
          if (_PIC_MOVER__UNKNOWN_ERROR_IN_PARTICLE_MOTION__STOP_EXECUTION_ == _PIC_MODE_ON_) {
            exit(__LINE__,__FILE__,"Error: cannot find a face to place the particle");
          }
          else {
            double Rate;

            Rate=startNode->block->GetLocalParticleWeight(spec)*PIC::ParticleBuffer::GetIndividualStatWeightCorrection(ptr)/
                startNode->block->GetLocalTimeStep(spec);

            PIC::Mover::Sampling::Errors::AddRemovedParticleData(Rate,spec,__LINE__,__FILE__);
        PIC::ParticleEvents::RecordParticle(PIC::ParticleEvents::NumericalRemoval,ptr,startNode,__LINE__);

            //remove the particle
            PIC::ParticleBuffer::DeleteParticle(ptr);
            return _PARTICLE_LEFT_THE_DOMAIN_;
          }
        }

        double cVel=0.0;

        for (int idim=0;idim<DIM;idim++) {
          xInit[idim]+=minTimeOfFlight*ClosestFace->ExternalNormal[idim];
          cVel+=xInit[idim]*ClosestFace->ExternalNormal[idim];
        }

        //apply boundary condition procedure if needed
        if (cVel<=0.0) {

        }


        IntersectionFace=ClosestFace;
        memcpy(xFinal,xInit,3*sizeof(double));
        dtMin=0.0;
      }
      else {
        memcpy(xFinal,xInit,3*sizeof(double));
        dtMin=0.0;
      }

      vFinal[0]=vInit[0]+dtMin*acclInit[0];
      vFinal[1]=vInit[1]+dtMin*acclInit[1];
      vFinal[2]=vInit[2]+dtMin*acclInit[2];



      lastIntersectedTriangleFace=IntersectionFace;

      switch (_AMR_SYMMETRY_MODE_) {
      case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
        newNode = PIC::Mesh::mesh->findTreeNode(xFinal, middleNode);
        break;
      default:
        exit(__LINE__, __FILE__, "Error: the option is not defined");
      }


      do {
        code=(ProcessTriangleCutFaceIntersection!=NULL) ? ProcessTriangleCutFaceIntersection(ptr,xFinal,vFinal,IntersectionFace,newNode) : _PARTICLE_DELETED_ON_THE_FACE_;

        if (code==_PARTICLE_DELETED_ON_THE_FACE_) {
          PIC::ParticleBuffer::DeleteParticle(ptr);
          return _PARTICLE_LEFT_THE_DOMAIN_;
        }
      } while (vFinal[0]*IntersectionFace->ExternalNormal[0]+vFinal[1]*IntersectionFace->ExternalNormal[1]+vFinal[2]*IntersectionFace->ExternalNormal[2]<=0.0);

    }
    else if (ParticleIntersectionCode==_INTERNAL_SPHERE_MIN_DT_INTERSECTION_CODE_UTSNFTT_) {
      int code;

      xFinal[0]=xInit[0]+dtMin*vInit[0];
      xFinal[1]=xInit[1]+dtMin*vInit[1];
      xFinal[2]=xInit[2]+dtMin*vInit[2];

      vFinal[0]=vInit[0]+dtMin*acclInit[0];
      vFinal[1]=vInit[1]+dtMin*acclInit[1];
      vFinal[2]=vInit[2]+dtMin*acclInit[2];

      FirstBoundaryFlag=true;

      lastInternalBoundaryDescriptor=InternalBoundaryDescriptor_dtMin;

      double r[3] = {0.0, 0.0, 0.0};

      switch(_AMR_SYMMETRY_MODE_) {
      case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
        newNode = PIC::Mesh::mesh->findTreeNode(xFinal, middleNode);
        break;
      case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
        r[0] = sqrt(xFinal[0] * xFinal[0] + xFinal[1] * xFinal[1] + xFinal[2] * xFinal[2]);
        newNode = PIC::Mesh::mesh->findTreeNode(r, middleNode);
        break;
      default:
        exit(__LINE__, __FILE__, "Error: the option is nor defined");
        break;
      }

#if DIM == 3
      code=((cInternalSphericalData*)(InternalBoundaryDescriptor_dtMin->BoundaryElement))->ParticleSphereInteraction(spec,ptr,xFinal,vFinal,dtTotal,(void*)newNode,InternalBoundaryDescriptor_dtMin->BoundaryElement);
#elif DIM == 2
      exit(__LINE__,__FILE__,"not implemented");
#else
      code=((cInternalSphere1DData*)(InternalBoundaryDescriptor_dtMin->BoundaryElement))->ParticleSphereInteraction(spec,ptr,xFinal,vFinal,dtTotal,(void*)newNode,InternalBoundaryDescriptor_dtMin->BoundaryElement);
#endif


      if (code==_PARTICLE_DELETED_ON_THE_FACE_) {
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      }
    }
    else if (ParticleIntersectionCode==_BLOCK_FACE_MIN_DT_INTERSECTION_CODE_UTSNFTT_) {

      if (startNode->FirstTriangleCutFace!=NULL) {
        //use the first order integration if 'startNode' contains cut-faces, but no intersection with them is determened for the 1st order scheme

        xFinal[0]=xInit[0]+dtMin*vInit[0];
        xFinal[1]=xInit[1]+dtMin*vInit[1];
        xFinal[2]=xInit[2]+dtMin*vInit[2];

        vFinal[0]=vInit[0]+dtMin*acclInit[0];
        vFinal[1]=vInit[1]+dtMin*acclInit[1];
        vFinal[2]=vInit[2]+dtMin*acclInit[2];
      }
      else {
        xFinal[0]=xInit[0]+dtMin*vMiddle[0];
        xFinal[1]=xInit[1]+dtMin*vMiddle[1];
        xFinal[2]=xInit[2]+dtMin*vMiddle[2];

        vFinal[0]=vInit[0]+dtMin*acclMiddle[0];
        vFinal[1]=vInit[1]+dtMin*acclMiddle[1];
        vFinal[2]=vInit[2]+dtMin*acclMiddle[2];
      }

      FirstBoundaryFlag=false;

      //check if the particle is outside ofthe block - force the particle outside of the block if its needed
      switch(_AMR_SYMMETRY_MODE_) {
      case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
        for (idim=0;idim<DIM;idim++) {
          double EPS=PIC::Mesh::mesh->EPS;

          if (xFinal[idim]<xminBlock[idim]+EPS) xFinal[idim]=xminBlock[idim]-EPS;
          if (xFinal[idim]>xmaxBlock[idim]-EPS) xFinal[idim]=xmaxBlock[idim]+EPS;

        }

        newNode=PIC::Mesh::mesh->findTreeNode(xFinal,middleNode);

        if (newNode!=NULL) {
          if (newNode->IsUsedInCalculationFlag==false) {
            PIC::ParticleEvents::RecordParticle(PIC::ParticleEvents::NumericalRemoval,ptr,startNode,__LINE__);
            PIC::ParticleBuffer::DeleteParticle(ptr);
            return _PARTICLE_LEFT_THE_DOMAIN_;
          }
          else if (newNode->block==NULL) {
            cout << "$PREFIX: Most probably the time step is too large. Error at " << __FILE__ << "@" << __LINE__  << endl;
            cout << "$PREFIX: newNode->block==NULL" << endl;
            cout << "$PREFIX: ThisThread=" << PIC::ThisThread << ", newNode->Thread=" << newNode->Thread << endl;
            cout << "$PREFIX: x=" << xFinal[0] << ", " << xFinal[1] << ", " << xFinal[2] << endl;
            cout << "$PREFIX: v=" << vFinal[0] << ", " << vFinal[1] << ", " << vFinal[2] << endl;
            cout << "$PREFIX: spec=" << spec << endl;
            cout << "$PREFIX: newNode->xmin=" << newNode->xmin[0] << ", " << newNode->xmin[1] << ", " << newNode->xmin[2] << endl;
            cout << "$PREFIX: newNode->xmax=" << newNode->xmax[0] << ", " << newNode->xmax[1] << ", " << newNode->xmax[2] << endl;
          }
        }
        break;
      case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
      {
        // xFinal is the Cartesian intersection with a spherical radial block
        // face.  Probe across that face in the one-dimensional AMR radial
        // coordinate, then nudge the Cartesian point just inside the selected
        // neighbor.  This is the second-order counterpart of the established
        // first-order spherical trace path.
        const double radius=std::sqrt(xFinal[0]*xFinal[0]+
            xFinal[1]*xFinal[1]+xFinal[2]*xFinal[2]);
        const double direction=(nface_dtMin==0) ? -1.0 : 1.0;
        double radialProbe[3]={radius+direction*
            (startNode->xmax[0]-startNode->xmin[0])/100.0,0.0,0.0};
        newNode=PIC::Mesh::mesh->findTreeNode(radialProbe,startNode);

        if (newNode==NULL) {
          PIC::ParticleBuffer::DeleteParticle(ptr);
          return _PARTICLE_LEFT_THE_DOMAIN_;
        }
        if (newNode->IsUsedInCalculationFlag==false) {
          PIC::ParticleBuffer::DeleteParticle(ptr);
          return _PARTICLE_LEFT_THE_DOMAIN_;
        }
        if (newNode->block==NULL)
          exit(__LINE__,__FILE__,
              "second-order spherical face neighbor is not allocated");

        double destinationRadius=radius;
        if (destinationRadius<=newNode->xmin[0])
          destinationRadius=newNode->xmin[0]+PIC::Mesh::mesh->EPS;
        if (destinationRadius>=newNode->xmax[0])
          destinationRadius=newNode->xmax[0]-PIC::Mesh::mesh->EPS;
        if (!(radius>0.0) || !(destinationRadius>0.0))
          exit(__LINE__,__FILE__,
              "invalid radius at second-order spherical block face");

        const double radialScale=destinationRadius/radius;
        for (int dimension=0;dimension<3;dimension++)
          xFinal[dimension]*=radialScale;
      }
        break;
      default:
        exit(__LINE__,__FILE__,"Error: the option is nor defined");
        break;
      }


      // A local-timestep transfer either uses the new constant-weight
      // split/roulette algorithm or, in legacy builds, the historical
      // individual weight-correction formula.
#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
      if (newNode!=NULL) {
#if DIM == 1
        if (_AMR_SYMMETRY_MODE_==_AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_)
          NormalizeSphericalParticleState(xFinal,vFinal);
#endif
        if (!PrepareLocalTimeStepFaceTransfer(ptr,spec,startNode,newNode,
                xFinal,vFinal,dtTotal,localTimeStepClones)) {
          return _PARTICLE_LEFT_THE_DOMAIN_;
        }

        // Finish this mover invocation at the face.  The continuation sweep
        // resumes the preserved fractional interval after list commit/MPI
        // exchange, preventing access beyond the remote ghost-block layer.
        MovingTimeFinished=true;
      }
#else
      // Legacy local-weight path: change the individual correction and keep
      // integrating through subsequent blocks in this same mover call.
#if _SIMULATION_TIME_STEP_MODE_ == _SPECIES_DEPENDENT_GLOBAL_TIME_STEP_
      //do nothing
#elif _SIMULATION_TIME_STEP_MODE_ == _SINGLE_GLOBAL_TIME_STEP_
      // do nothing  
#elif _SIMULATION_TIME_STEP_MODE_ == _SPECIES_DEPENDENT_LOCAL_TIME_STEP_
      double WeightCorrectionFactor,TimeStepRatio;

      if (newNode!=NULL) {
        TimeStepRatio=newNode->block->GetLocalTimeStep(spec)/startNode->block->GetLocalTimeStep(spec);
        WeightCorrectionFactor=PIC::ParticleBuffer::GetIndividualStatWeightCorrection(ParticleData)*startNode->block->GetLocalParticleWeight(spec)*TimeStepRatio/newNode->block->GetLocalParticleWeight(spec);
        PIC::ParticleBuffer::SetIndividualStatWeightCorrection(WeightCorrectionFactor,ParticleData);

        dtTotal*=TimeStepRatio;
      }

#else
      exit(__LINE__,__FILE__,"Error: option is not recognized");
#endif
#endif

    }
    else if (ParticleIntersectionCode==_UNDEFINED_MIN_DT_INTERSECTION_CODE_UTSNFTT_) {

      if (startNode->FirstTriangleCutFace!=NULL) {
        //use the first order integration if 'startNode' contains cut-faces, but no intersection with them is determened for the 1st order scheme

        xFinal[0]=xInit[0]+dtMin*vInit[0];
        xFinal[1]=xInit[1]+dtMin*vInit[1];
        xFinal[2]=xInit[2]+dtMin*vInit[2];

        vFinal[0]=vInit[0]+dtMin*acclInit[0];
        vFinal[1]=vInit[1]+dtMin*acclInit[1];
        vFinal[2]=vInit[2]+dtMin*acclInit[2];
      }
      else {
        xFinal[0]=xInit[0]+dtMin*vMiddle[0];
        xFinal[1]=xInit[1]+dtMin*vMiddle[1];
        xFinal[2]=xInit[2]+dtMin*vMiddle[2];

        vFinal[0]=vInit[0]+dtMin*acclMiddle[0];
        vFinal[1]=vInit[1]+dtMin*acclMiddle[1];
        vFinal[2]=vInit[2]+dtMin*acclMiddle[2];
      }

      FirstBoundaryFlag=false;

      switch (_AMR_SYMMETRY_MODE_) {
      case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
        newNode=PIC::Mesh::mesh->findTreeNode(xFinal,middleNode);
        break;
      case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
      {
        // The DIM1 AMR tree is indexed by radius although xFinal is a
        // Cartesian trajectory state.  The no-intersection path must use the
        // same radial lookup as the block-face and internal-sphere paths.
        double radialPosition[3]={
            std::sqrt(xFinal[0]*xFinal[0]+xFinal[1]*xFinal[1]+
                xFinal[2]*xFinal[2]),0.0,0.0};
        newNode=PIC::Mesh::mesh->findTreeNode(radialPosition,middleNode);
      }
        break;
      default:
        exit(__LINE__,__FILE__,"Error: the option is nor defined");
        break;
      }

    }
    else {
      exit(__LINE__,__FILE__,"Error: the option is nor defined");
    }

    if (newNode==NULL) {
      double dtIntersection=-1.0;

      //the particle left the computational domain
      int code=_PARTICLE_DELETED_ON_THE_FACE_;

#if _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ == _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__DELETE_
      //do nothing -> the particle deleting code is already set
#else
      //call the function that process particles that leaved the coputational domain
      //       if (ProcessOutsideDomainParticles!=NULL) {
      //determine through which face the particle left the domain

      int idim,nface,nIntersectionFace=-1;
      double cx,cv,r0[3],dt;

      for (nface=0;nface<6;nface++) {
        for (idim=0,cx=0.0,cv=0.0;idim<3;idim++) {
          r0[idim]=xInit[idim]-ExternalBoundaryFaceTable[nface].x0[idim];
          cx+=r0[idim]*ExternalBoundaryFaceTable[nface].norm[idim];
          cv+=vMiddle[idim]*ExternalBoundaryFaceTable[nface].norm[idim];
        }

        if (cv>0.0) {
          dt=-cx/cv;

          if ( ((dtIntersection<0.0)||(dt<dtIntersection)) && (dt>0.0) ) {
            double cE0=0.0,cE1=0.0;

            for (idim=0;idim<3;idim++) {
              c=r0[idim]+dt*vMiddle[idim];

              cE0+=c*ExternalBoundaryFaceTable[nface].e0[idim],cE1+=c*ExternalBoundaryFaceTable[nface].e1[idim];
            }

            if ((cE0<-PIC::Mesh::mesh->EPS)||(cE0>ExternalBoundaryFaceTable[nface].lE0+PIC::Mesh::mesh->EPS) || (cE1<-PIC::Mesh::mesh->EPS)||(cE1>ExternalBoundaryFaceTable[nface].lE1+PIC::Mesh::mesh->EPS)) continue;

            nIntersectionFace=nface,dtIntersection=dt;
          }
        }
      }

      if (nIntersectionFace==-1) exit(__LINE__,__FILE__,"Error: cannot find the face of the intersection");

      for (idim=0;idim<3;idim++) {
        xInit[idim]+=dtIntersection*vMiddle[idim]-ExternalBoundaryFaceTable[nIntersectionFace].norm[idim]*PIC::Mesh::mesh->EPS;
        vInit[idim]+=dtIntersection*acclMiddle[idim];
      } 

      newNode=PIC::Mesh::mesh->findTreeNode(xInit,middleNode);

      if (newNode==NULL) {
        //the partcle is outside of the domain -> correct particle location and determine the newNode;
        double xmin[3],xmax[3];
        int ii;

        memcpy(xmin,PIC::Mesh::mesh->xGlobalMin,3*sizeof(double));
        memcpy(xmax,PIC::Mesh::mesh->xGlobalMax,3*sizeof(double));

        for (ii=0;ii<3;ii++) {
          if (xmin[ii]>=xInit[ii]) xInit[ii]=xmin[ii]+PIC::Mesh::mesh->EPS; 
          if (xmax[ii]<=xInit[ii]) xInit[ii]=xmax[ii]-PIC::Mesh::mesh->EPS;
        }

        newNode=PIC::Mesh::mesh->findTreeNode(xInit,middleNode);           

        if (newNode==NULL) exit(__LINE__,__FILE__,"Error: cannot find the node");
      }

#if _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ == _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__USER_FUNCTION_
      code=ProcessOutsideDomainParticles(ptr,xInit,vInit,nIntersectionFace,newNode);
#elif _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ == _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__PERIODIC_CONDITION_
      exit(_LINE__,__FILE__,"Error: not implemented");
#elif _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ == _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__SPECULAR_REFLECTION_
      //reflect the particle back into the domain
      {
        double c=0.0;
        for (int idim=0;idim<3;idim++) c+=ExternalBoundaryFaceTable[nIntersectionFace].norm[idim]*vInit[idim];
        for (int idim=0;idim<3;idim++) vInit[idim]-=2.0*c*ExternalBoundaryFaceTable[nIntersectionFace].norm[idim];
      }

      code=_PARTICLE_REJECTED_ON_THE_FACE_;
#else
      exit(__LINE__,__FILE__,"Error: the option is unknown");
#endif



      memcpy(vFinal,vInit,3*sizeof(double));
      memcpy(xFinal,xInit,3*sizeof(double));
      //       }
#endif //_PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ == _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__DELETE

      switch (code) {
      case _PARTICLE_DELETED_ON_THE_FACE_:
        PIC::ParticleEvents::RecordDomainExit(ptr,startNode,xInit,vInit);
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      case _PARTICLE_REJECTED_ON_THE_FACE_:
        dtTotal+=dtMin-dtIntersection;
        dtMin=dtIntersection;
        MovingTimeFinished=false;
        break;
      default:
        exit(__LINE__,__FILE__,"Error: not implemented");
      }
    }


    //check the possible photolytic reactions
    ProcessPhotoChemistry:




if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) { 
if (_PIC_DEBUGGER_MODE__VARIABLE_VALUE_RANGE_CHECK_ == _PIC_DEBUGGER_MODE__VARIABLE_VALUE_RANGE_CHECK_ON_) { 
    PIC::Debugger::CatchOutLimitValue(vFinal,DIM,__LINE__,__FILE__);
    PIC::Debugger::CatchOutLimitValue(xFinal,DIM,__LINE__,__FILE__);
}}


    //check whether a partice is inside the body
    bool CheckBoundaryIntersectionFlag=false;

    if (startNode->FirstTriangleCutFace!=NULL) CheckBoundaryIntersectionFlag=true;
    else {
      if (newNode!=NULL) if (newNode->FirstTriangleCutFace!=NULL) CheckBoundaryIntersectionFlag=true;
    }

    if (CheckBoundaryIntersectionFlag==true) {
      CutCell::cTriangleFaceDescriptor *t;
      bool flag=false;
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* NodeList[2]={newNode,startNode};

      //Search for the face crossed between points 'xInit' and 'xFinal'.  Only a crossing INTO the body counts, and the
      //earliest one.  A crossing out of the body (r0<0<r1) needs nothing: it used to move the particle back onto that
      //face, and a particle that starts on the surface and moves away from it (r0 is then a rounding error, of either
      //sign) lost the whole step and stayed on the surface (cut-surface mover test).  The first crossing found was
      //taken, not the earliest one.
      CutCell::cTriangleFace *CrossedFace=NULL;
      double tCrossed=2.0;

      for (int iFace=0;iFace<2;iFace++) if (NodeList[iFace]!=NULL) for (t=NodeList[iFace]->FirstTriangleCutFace;t!=NULL;t=t->next) {
        double x0Face[3],FaceNorm[3];

        //skip the face the particle has been placed on by the boundary condition of the previous cycle (it leaves the
        //face with v.n>0, and the search above skips that face as well): xInit lies on its plane, so the sign of r0
        //below is the sign of a rounding error; when it was negative the step was taken for a crossing of that face,
        //xFinal was moved back onto it, and the particle stayed on the surface for the rest of the simulation
        //(CG-dust-test: such particles are classified as inside the nucleus)
        if (t->TriangleFace==lastIntersectedTriangleFace_LastCycle) continue;

        memcpy(x0Face,t->TriangleFace->x0Face,3*sizeof(double));
        memcpy(FaceNorm,t->TriangleFace->ExternalNormal,3*sizeof(double));

        double r0=(xInit[0]-x0Face[0])*FaceNorm[0] + (xInit[1]-x0Face[1])*FaceNorm[1] + (xInit[2]-x0Face[2])*FaceNorm[2];
        double r1=(xFinal[0]-x0Face[0])*FaceNorm[0] + (xFinal[1]-x0Face[1])*FaceNorm[1] + (xFinal[2]-x0Face[2])*FaceNorm[2];

        //(a segment along the face does not cross it: r0-r1 has to exceed GrazingCosine of its length and the rounding of
        //r0 and r1; a particle that moves in the plane of a face, r0 and r1 being rounding errors, was stopped at the
        //"crossing" and lost the rest of the step)
        const double rScale=std::max(std::max(fabs(xInit[0]),fabs(xInit[1])),std::max(fabs(xInit[2]),std::max(fabs(x0Face[0]),std::max(fabs(x0Face[1]),fabs(x0Face[2])))));
        const double rMin=std::max(GrazingCosine*sqrt(pow(xFinal[0]-xInit[0],2)+pow(xFinal[1]-xInit[1],2)+pow(xFinal[2]-xInit[2],2)),256.0*DBL_EPSILON*rScale);

        if ((r0>0.0)&&(r1<0.0)&&(r0-r1>rMin)) {
          //points 'xInit' and 'xFinal' are located on the outer and on the inner side of the plane of the face 't'
          double tFace;

          if ((t->TriangleFace->IntervalIntersection(xInit,xFinal,tFace,0.0)==true)&&(tFace<tCrossed)) {
            CrossedFace=t->TriangleFace,tCrossed=tFace;
          }
        }
      }

      if (CrossedFace!=NULL) {
        //the particle trajectory has intersected the surface
        //1. move the particle to the surface
        //2. if the particle velocity is derected inside the body than apple the boundary conditions
        double *FaceNorm=CrossedFace->ExternalNormal;

        for (int idim=0;idim<3;idim++) xFinal[idim]=xInit[idim]+tCrossed*(xFinal[idim]-xInit[idim]);
        newNode=PIC::Mesh::mesh->findTreeNode(xFinal,newNode);

        //check the direction of the particle velocity;
        //the normal of the trangle is directed inside the domain
        double c=vFinal[0]*FaceNorm[0]+vFinal[1]*FaceNorm[1]+vFinal[2]*FaceNorm[2];

        //Only a particle that moves into the body (c<0) gets the boundary condition.  With c=0 the particle moves
        //along the face; a specular reflection does not change that, and the loop below did not end (cut-surface
        //mover test: a particle sliding on a face).
        if (c<-GrazingCosine*Vector3D::Length(vFinal)) {
          //apply boundary condition procedure
          int code,nBoundaryConditionCalls=0;

          do {
            code=(ProcessTriangleCutFaceIntersection!=NULL) ? ProcessTriangleCutFaceIntersection(ptr,xFinal,vFinal,CrossedFace,newNode) : _PARTICLE_DELETED_ON_THE_FACE_;

            if (code==_PARTICLE_DELETED_ON_THE_FACE_) {
              PIC::ParticleBuffer::DeleteParticle(ptr);
              return _PARTICLE_LEFT_THE_DOMAIN_;
            }

            if (++nBoundaryConditionCalls>=MaxCutFaceBoundaryConditionCalls) {
              PIC::ParticleEvents::RecordParticle(PIC::ParticleEvents::NumericalRemoval,ptr,startNode,__LINE__);
              PIC::ParticleBuffer::DeleteParticle(ptr);
              return _PARTICLE_LEFT_THE_DOMAIN_;
            }
          } while (vFinal[0]*FaceNorm[0]+vFinal[1]*FaceNorm[1]+vFinal[2]*FaceNorm[2]<-GrazingCosine*Vector3D::Length(vFinal));
        }

        //continue the trajectory calculation setting that the particle is ejected from the surface
        lastIntersectedTriangleFace=CrossedFace;
        flag=true;
      }
    }

    //verify that sign of the time of flight before and after particle moving step has not changed
    if ((startNode->FirstTriangleCutFace!=NULL)||(startNode->neibCutFaceListDescriptorList!=NULL)) {
      CutCell::cTriangleFaceDescriptor *t;
      CutCell::cTriangleFace *TriangleFace;

      //reset the counter
      PIC::Mesh::IrregularSurface::CutFaceAccessCounter::IncrementCounter(); 


      for (int ipass=0;ipass<2;ipass++)  {
        cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>::cCutFaceListDescriptor* D;
        cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>::cCutFaceListDescriptor descTemp;

        switch (ipass) {
        case 0:
          //create a temporary descriptor such that case ipass==0 and ipass==1 are processed with the same procedure
          descTemp.next=NULL;
          descTemp.node=startNode;
          descTemp.FirstTriangleCutFace=startNode->FirstTriangleCutFace;
          D=&descTemp;
          break;
        case 1:
          D=startNode->neibCutFaceListDescriptorList;
          break;
        }

        for (;D!=NULL;D=D->next) for (t=D->FirstTriangleCutFace;t!=NULL;t=t->next) if ((TriangleFace=t->TriangleFace)!=lastIntersectedTriangleFace) {
          if (PIC::Mesh::IrregularSurface::CutFaceAccessCounter::IsFirstAccecssWithAccessCounterUpdate(TriangleFace)==true) if (TriangleFace!=lastIntersectedTriangleFace_LastCycle)  {
            double xIntersection[3];
            double c=0.0,*xFace=TriangleFace->x0Face;

            for (int idim=0;idim<3;idim++ ) c+=(xFinal[idim]-xFace[idim])*(xInit[idim]-xFace[idim]);

            if (false) if (c<=0.0) if ( /*(BeforeMotionFlag!=AfterMotionFlag)  ||*/ (TriangleFace->IntervalIntersection(xInit,xFinal,xIntersection,0.0)==true) ) {
              cout << "Sign of the flight time has different before and after the motion step => probably the face has been intersected; apply the boundary condition procedure" << endl;

              do {
                int code=(ProcessTriangleCutFaceIntersection!=NULL) ? ProcessTriangleCutFaceIntersection(ptr,xFinal,vFinal,t->TriangleFace,newNode) : _PARTICLE_DELETED_ON_THE_FACE_;

                if (code==_PARTICLE_DELETED_ON_THE_FACE_) {
                  PIC::ParticleBuffer::DeleteParticle(ptr);
                  return _PARTICLE_LEFT_THE_DOMAIN_;
                }
              }
              while (Vector3D::DotProduct(vFinal,t->TriangleFace->ExternalNormal)<=0.0);

              lastIntersectedTriangleFace=t->TriangleFace;
              TriangleFace->GetRandomPosition(xFinal,0.0);
              newNode=PIC::Mesh::mesh->findTreeNode(xFinal,newNode);

              goto ExitCorrections;

            }
          }
        }
      }
    }
    ExitCorrections:


    //adjust the value of 'startNode'
    startNode=newNode;
    memcpy(vInit,vFinal,3*sizeof(double));
    memcpy(xInit,xFinal,3*sizeof(double));

  }

#if _PIC_PARTICLE_TRACKER_MODE_ == _PIC_MODE_ON_
#if _PIC_PARTICLE_TRACKER__TRACKING_CONDITION_MODE__DYNAMICS_ == _PIC_MODE_ON_
  PIC::ParticleTracker::ApplyTrajectoryTrackingCondition(xFinal,vFinal,spec,ParticleData,(void*)newNode);
#endif
#endif


  //check if the particle is outside of the internal surfaces. In a case if the particle is inside an internal surface -> correct its position and exdcute the boundary condition procedure
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
  for (InternalBoundaryDescriptor=startNode->InternalBoundaryDescriptorList;InternalBoundaryDescriptor!=NULL;InternalBoundaryDescriptor=InternalBoundaryDescriptor->nextInternalBCelement) {

    switch (InternalBoundaryDescriptor->BondaryType) {
    case _INTERNAL_BOUNDARY_TYPE_SPHERE_: case _INTERNAL_BOUNDARY_TYPE_1D_SPHERE_:

#if DIM == 3
      Sphere=(cInternalSphericalData*)(InternalBoundaryDescriptor->BoundaryElement);
      Sphere->GetSphereGeometricalParameters(x0Sphere,radiusSphere);
#elif DIM == 2
      exit(__LINE__,__FILE__,"not implemented");
#else
      Sphere1D=(cInternalSphere1DData*)(InternalBoundaryDescriptor->BoundaryElement);
      Sphere1D->GetSphereGeometricalParameters(x0Sphere,radiusSphere);
#endif

      dx=xFinal[0]-x0Sphere[0],dy=xFinal[1]-x0Sphere[1],dz=xFinal[2]-x0Sphere[2];
      c=dx*dx+dy*dy+dz*dz-radiusSphere*radiusSphere;

      if (c<0.0) {
        //the particle is inside the sphese
        //1. project the particle on the surface of the spehre
        //2. apply boundary conditions

        double l=0.0;
        int code;

        l=sqrt(dx*dx+dy*dy+dz*dz);
        l=(radiusSphere+PIC::Mesh::mesh->EPS)/l;

        xFinal[0]=x0Sphere[0]+l*dx;
        xFinal[1]=x0Sphere[1]+l*dy;
        xFinal[2]=x0Sphere[2]+l*dz;
        startNode=PIC::Mesh::mesh->findTreeNode(xFinal,startNode);

        FirstBoundaryFlag=true;
#if DIM == 3
        code=Sphere->ParticleSphereInteraction(spec,ptr,xInit,vInit,dtTotal,(void*)startNode,InternalBoundaryDescriptor->BoundaryElement);
#elif DIM == 2
        exit(__LINE__,__FILE__,"not implemented");
#else
        code=Sphere1D->ParticleSphereInteraction(spec,ptr,xInit,vInit,dtTotal,(void*)startNode,InternalBoundaryDescriptor->BoundaryElement);
#endif

        if (code==_PARTICLE_DELETED_ON_THE_FACE_) {
          PIC::ParticleBuffer::DeleteParticle(ptr);
          return _PARTICLE_LEFT_THE_DOMAIN_;
        }
      }
      break;
    case _INTERNAL_BOUNDARY_TYPE_BODY_OF_ROTATION_:
      Nucleus=(cInternalRotationBodyData*)(InternalBoundaryDescriptor->BoundaryElement);
      Nucleus->GetSphereGeometricalParameters(x0Nucleus,lNucleus,xmin,xmax);

      Nucleus->SurfaceCurve(rSurface,xFinal[0]);
      if(xmin<=xFinal[0] && xmax>=xFinal[0] && rSurface>sqrt(xFinal[1]*xFinal[1]+xFinal[2]*xFinal[2])) {
        //the particle is inside the nucleus                                                                                                                     
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      }

      break;
    case _INTERNAL_BOUNDARY_TYPE_NASTRAN_SURFACE_:
#if  _PIC_CONTROL_PARTICLE_INSIDE_NASTRAN_SURFACE_ == _PIC_MODE_ON_
      if (CutCell::CheckPointInsideDomain(xFinal,CutCell::BoundaryTriangleFaces,CutCell::nBoundaryTriangleFaces,false,0.0*PIC::Mesh::mesh->EPS)==false) {
        exit(__LINE__,__FILE__,"The point is outside of the domain");
      }
#endif
      break;
    default:
      exit(__LINE__,__FILE__,"Error: the option is not recognized");
    }
  }
#endif



  //Rotate particle position and velocity when symmetry is accounted
  switch(_AMR_SYMMETRY_MODE_) {
  case _AMR_SYMMETRY_MODE_PLANAR_SYMMETRY_:
    //do nothing
    break;
  case _AMR_SYMMETRY_MODE_SPHERICAL_SYMMETRY_:
  {
    double r,l,v1[3],cosTz,sinTz,cosTy,sinTy;

    r=sqrt(pow(xFinal[0],2)+pow(xFinal[1],2)+pow(xFinal[2],2));

    if (r>1.0E-20) {
      double xfinal[3];

      xfinal[0]=xFinal[0]/r,xfinal[1]=xFinal[1]/r,xfinal[2]=xFinal[2]/r;
      l=sqrt(pow(xfinal[0],2)+pow(xfinal[1],2));

      if (l>1.0E-20) {
        cosTz=xfinal[0]/l,sinTz=xfinal[1]/l;
        cosTy=l,sinTy=xfinal[2];
      }
      else cosTz=1.0,sinTz=0.0,sinTy=xfinal[2],cosTy=0.0;

      v1[0]=cosTy*cosTz*vFinal[0]+cosTy*sinTz*vFinal[1]+sinTy*vFinal[2];
      v1[1]=-sinTz*vFinal[0]+cosTz*vFinal[1];
      v1[2]=-sinTy*cosTz*vFinal[0]-sinTy*sinTz*vFinal[1]+cosTy*vFinal[2];

      vFinal[0]=v1[0],vFinal[1]=v1[1],vFinal[2]=v1[2];
      xFinal[0]=r,xFinal[1]=0.0,xFinal[2]=0.0;
    }
  }
  break;
  default:
    exit(__LINE__,__FILE__,"Error: the option is not found");
    break;
  }

  if ((LocalCellNumber=PIC::Mesh::mesh->FindCellIndex(xFinal,i,j,k,startNode,false))==-1) exit(__LINE__,__FILE__,"Error: cannot find the cellwhere the particle is located4");


  //check if the block is allocated
  if (startNode->block==NULL) {
    cout << "$PREFIX: Most probably the time step is too large. Error at " << __FILE__ << "@" << __LINE__  << endl;
    cout << "$PREFIX: startNode->block==NULL" << endl;
    cout << "$PREFIX: ThisThread=" << PIC::ThisThread << ", startNode->Thread=" << startNode->Thread << endl;
    cout << "$PREFIX: x=" << xFinal[0] << ", " << xFinal[1] << ", " << xFinal[2] << endl;
    cout << "$PREFIX: v=" << vFinal[0] << ", " << vFinal[1] << ", " << vFinal[2] << endl;
    cout << "$PREFIX: spec=" << spec << endl;
    cout << "$PREFIX: startNode->xmin=" << startNode->xmin[0] << ", " << startNode->xmin[1] << ", " << startNode->xmin[2] << endl;
    cout << "$PREFIX: startNode->xmax=" << startNode->xmax[0] << ", " << startNode->xmax[1] << ", " << startNode->xmax[2] << endl;
  }

  PIC::ParticleBuffer::SetV(vFinal,ParticleData);
  PIC::ParticleBuffer::SetX(xFinal,ParticleData);

  PIC::Mesh::cDataBlockAMR *block;

  if ((block=startNode->block)==NULL) {
    exit(__LINE__,__FILE__,"Error: the block is empty. Most probably hte tiime step is too long");
  }

#if _PIC_MOVER__MPI_MULTITHREAD_ == _PIC_MODE_ON_
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  long int tempFirstCellParticle=atomic_exchange(block->tempParticleMovingListTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k),ptr);
  PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);

  if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
  long int tempFirstCellParticle,*tempFirstCellParticlePtr;

  tempFirstCellParticlePtr=block->tempParticleMovingListTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k);
  tempFirstCellParticle=(*tempFirstCellParticlePtr);

  PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);
  *tempFirstCellParticlePtr=ptr;

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable* ThreadTempParticleMovingData=block->GetTempParticleMovingListMultiThreadTable(omp_get_thread_num(),i,j,k);

  PIC::ParticleBuffer::SetNext(ThreadTempParticleMovingData->first,ParticleData);
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  if (ThreadTempParticleMovingData->last==-1) ThreadTempParticleMovingData->last=ptr;
  if (ThreadTempParticleMovingData->first!=-1) PIC::ParticleBuffer::SetPrev(ptr,ThreadTempParticleMovingData->first);
  ThreadTempParticleMovingData->first=ptr;

#else
#error The option is unknown
#endif

#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
  // A zero-duration call inserts each sibling through the same symmetry,
  // cut-cell, tracker, and list code as the original.  Its copied positive
  // remainder fraction is deliberately not cleared here.
  for (std::vector<long int>::const_iterator clone=
           localTimeStepClones.begin();
       clone!=localTimeStepClones.end();++clone) {
    UniformWeight_UniformTimeStep_noForce_TraceTrajectory_BoundaryInjection_SecondOrder(
        *clone,0.0,startNode,false,NULL);
  }
#endif

  //save the trajectory point
#if _PIC_PARTICLE_TRACKER_MODE_ == _PIC_MODE_ON_
  PIC::ParticleTracker::RecordTrajectoryPoint(xFinal,vFinal,spec,ParticleData,(void*)startNode);
#endif

if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) { 
if (_PIC_DEBUGGER_MODE__VARIABLE_VALUE_RANGE_CHECK_ == _PIC_DEBUGGER_MODE__VARIABLE_VALUE_RANGE_CHECK_ON_) { 
  PIC::Debugger::CatchOutLimitValue(vFinal,DIM,__LINE__,__FILE__);
}}





  //=====================  DEBUG =========================
if (_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) { 

  if (PIC::ParticleBuffer::IsParticleAllocated(ParticleData)==false) {
    exit(__LINE__,__FILE__,"Error: an unallocated particle is intercepted");
  }



  cell=startNode->block->GetCenterNode(LocalCellNumber);

  if ((cell->Measure<=0.0)&&(startNode->Thread==PIC::Mesh::mesh->ThisThread)) {
    cout << "$PREFIX:" << __FILE__<< __LINE__ << endl;


    cout << "$PREFIX:Error: cell has zero volume (" <<__FILE__<< "@" << __LINE__ << ")" << endl;

    double r,rprobe[3]={0.0,0.0,0.0};
    int di,dj,dk;


    cout << "$PREFIX:x particle=";
    for (r=0.0,idim=0;idim<DIM;idim++) {
      r+=pow(xFinal[idim],2);
      cout << xFinal[idim] << " ";
    }

    cout << ", |x|= " << sqrt(r) << endl;

    for (dk=0;dk<=((DIM==3) ? 1 : 0);dk++) for (dj=0;dj<=((DIM>1) ? 1 : 0);dj++) for (di=0;di<=1;di++) {
      startNode->GetCornerNodePosition(rprobe,i+di,j+dj,k+dk);

      for (idim=0,r=0.0;idim<DIM;idim++) r+=pow(rprobe[idim],2);
      cout << "$PREFIX:Node ("<< i+di << "," << j+dj << "," << k+dk << "): r=" << rprobe[0] << "," << rprobe[1] << "," << rprobe[2] << ", |r|=" << sqrt(r) << endl;
    }


    double  vol=-1.0,xmin[3],xmax[3];

    if ((LocalCellNumber=PIC::Mesh::mesh->FindCellIndex(xFinal,i,j,k,startNode,false))==-1) exit(__LINE__,__FILE__,"Error: cannot find the cellwhere the particle is located4");

    xmin[0]=startNode->xmin[0]+i*(startNode->xmax[0]-startNode->xmin[0])/_BLOCK_CELLS_X_;
    xmin[1]=startNode->xmin[1]+j*(startNode->xmax[1]-startNode->xmin[1])/_BLOCK_CELLS_Y_;
    xmin[2]=startNode->xmin[2]+k*(startNode->xmax[2]-startNode->xmin[2])/_BLOCK_CELLS_Z_;

    xmax[0]=startNode->xmin[0]+(i+1)*(startNode->xmax[0]-startNode->xmin[0])/_BLOCK_CELLS_X_;
    xmax[1]=startNode->xmin[1]+(j+1)*(startNode->xmax[1]-startNode->xmin[1])/_BLOCK_CELLS_Y_;
    xmax[2]=startNode->xmin[2]+(k+1)*(startNode->xmax[2]-startNode->xmin[2])/_BLOCK_CELLS_Z_;

    vol=CutCell::GetRemainedBlockVolume(xmin,xmax,PIC::Mesh::mesh->EPS,1.0E-2,CutCell::BoundaryTriangleFaces,CutCell::nBoundaryTriangleFaces,startNode->FirstTriangleCutFace);

    if (CutCell::CheckPointInsideDomain(xFinal,CutCell::BoundaryTriangleFaces,CutCell::nBoundaryTriangleFaces,false,0.0*PIC::Mesh::mesh->EPS)==false) {
      cout << "xmin=" << xmin[0] << "  " << xmin[1] << "  " << xmin[2] << ",  xmax=" << xmax[0] << "  " << xmax[1] << "  " << xmax[2] << ", vol=" << vol << endl;
      exit(__LINE__,__FILE__,"The point is outside of the domain");
    }

    exit(__LINE__,__FILE__,"Error: the cell measure is not initialized");
  }
}
  //===================   END DEBUG ==============================



  return _PARTICLE_MOTION_FINISHED_;
}

int PIC::Mover::UniformWeight_UniformTimeStep_noForce_TraceTrajectory_SecondOrder(long int ptr,double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode)  {
  //The simplified mover (9349815c) records no trajectory points, so with the particle tracker on the
  //full mover is used: otherwise trajectory tracking stops without a message (test Periodic-BC
  //sampled 0 trajectories of its 10 particles).
  if (( _SIMULATION_TIME_STEP_MODE_ == _SINGLE_GLOBAL_TIME_STEP_)&&(_SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_)&&
      (_PIC_PARTICLE_TRACKER_MODE_ != _PIC_MODE_ON_)) {
    return UniformWeight_UniformTimeStep_noForce_TraceTrajectory_BoundaryInjection_Simplified(ptr,dtTotal,startNode,false);  
  }
  

  return UniformWeight_UniformTimeStep_noForce_TraceTrajectory_BoundaryInjection_SecondOrder(ptr,dtTotal,startNode,false);
}

//==================================================================
//simple particle mover that does not account for any force nor internal boundaries
int PIC::Mover::Simple(long int ptr, double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode) {
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *newNode=NULL;
  PIC::ParticleBuffer::byte *ParticleData;
  int idim,i,j,k,spec;
  double v[3],x[3];

  ParticleData=PIC::ParticleBuffer::GetParticleDataPointer(ptr);
  PIC::ParticleBuffer::GetV(v,ParticleData);
  PIC::ParticleBuffer::GetX(x,ParticleData);


  if (startNode->block==NULL) exit(__LINE__,__FILE__);
  if (startNode->Thread!=PIC::ThisThread) exit(__LINE__,__FILE__);
  if (PIC::Mesh::mesh->findTreeNode(x,startNode)!=startNode) exit(__LINE__,__FILE__);

  static long int nCall=0;
  nCall++;

  for (int idim=0;idim<3;idim++) {
    x[idim]+=v[idim]*dtTotal;
  }

  newNode=PIC::Mesh::mesh->findTreeNode(x,startNode);

  if (newNode==NULL) {
    //the particle left the computational domain
    int code=_PARTICLE_DELETED_ON_THE_FACE_;

    double l=0.0;

    for (int idim=0;idim<3;idim++) {
      double t=v[idim]*dtTotal;
      l+=t*t;
    }

    l=sqrt(l);


    //call the function that process particles that leaved the coputational domain
    switch (code) {
    case _PARTICLE_DELETED_ON_THE_FACE_:
      PIC::ParticleBuffer::DeleteParticle(ptr);
      return _PARTICLE_LEFT_THE_DOMAIN_;
    default:
      exit(__LINE__,__FILE__,"Error: not implemented");
    }
  }


  //finish the trajectory integration procedure
  PIC::Mesh::cDataBlockAMR *block;

  if (PIC::Mesh::mesh->FindCellIndex(x,i,j,k,newNode,false)==-1) exit(__LINE__,__FILE__,"Error: cannot find the cellwhere the particle is located");

  if ((block=newNode->block)==NULL) {
    double l=0.0;

    for (int idim=0;idim<3;idim++) {
      double t=v[idim]*dtTotal;
      l+=t*t;
    }


    l=sqrt(l);


    printf("Characteristic cell size=%e\n",startNode->GetCharacteristicCellSize());
    printf("Path passed by the particle=%e\n",l);

    exit(__LINE__,__FILE__,"Error: the block is empty. Most probably hte tiime step is too long");
  }

  PIC::ParticleBuffer::SetX(x,ParticleData);

#if _PIC_MOVER__MPI_MULTITHREAD_ == _PIC_MODE_ON_
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  long int tempFirstCellParticle=atomic_exchange(block->tempParticleMovingListTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k),ptr);

  PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);

  if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);


#elif _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
  long int tempFirstCellParticle,*tempFirstCellParticlePtr;

  tempFirstCellParticlePtr=block->tempParticleMovingListTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k);
  tempFirstCellParticle=(*tempFirstCellParticlePtr);

  PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);
  *tempFirstCellParticlePtr=ptr;

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable* ThreadTempParticleMovingData=block->GetTempParticleMovingListMultiThreadTable(omp_get_thread_num(),i,j,k);

  PIC::ParticleBuffer::SetNext(ThreadTempParticleMovingData->first,ParticleData);
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  if (ThreadTempParticleMovingData->last==-1) ThreadTempParticleMovingData->last=ptr;
  if (ThreadTempParticleMovingData->first!=-1) PIC::ParticleBuffer::SetPrev(ptr,ThreadTempParticleMovingData->first);
  ThreadTempParticleMovingData->first=ptr;
#else
#error The option is unknown
#endif



  return _PARTICLE_MOTION_FINISHED_;
}



int PIC::Mover::UniformWeight_UniformTimeStep_noForce_TraceTrajectory_BoundaryInjection_Simplified(
  long int ptr, 
  double dtTotal, 
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode, 
  bool FirstBoundaryFlag,
  CutCell::cTriangleFace *lastIntersectedTriangleFace) {
  
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* newNode;
  double dtMin = -1.0;
  PIC::ParticleBuffer::byte *ParticleData;
  double v[3], x[3] = {0.0, 0.0, 0.0}, *xminBlock, *xmaxBlock;
  int idim;

  double dtTotal_init=dtTotal; 
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode_init=startNode; 
  bool FirstBoundaryFlag_init=FirstBoundaryFlag;
  CutCell::cTriangleFace *lastIntersectedTriangleFace_init=lastIntersectedTriangleFace; 
  
  long int LocalCellNumber;
  int i, j, k;
  
  PIC::Mesh::cDataCenterNode *cell;
  bool MovingTimeFinished = false;
  
  static long int nCallCounter = 0;
  nCallCounter++;
  
  // Intersection type codes
  #define _UNDEFINED_MIN_DT_INTERSECTION_CODE_        0
  #define _BOUNDARY_FACE_MIN_DT_INTERSECTION_CODE_    1
  
  int ParticleIntersectionCode = _UNDEFINED_MIN_DT_INTERSECTION_CODE_;
  CutCell::cTriangleFace *IntersectionFace = NULL;
  CutCell::cTriangleFace *lastIntersectedTriangleFace_LastCycle = NULL;
  
  // Get particle data
  ParticleData = PIC::ParticleBuffer::GetParticleDataPointer(ptr);
  PIC::ParticleBuffer::GetV(v, ParticleData);
  PIC::ParticleBuffer::GetX(x, ParticleData);

  // Track previous node for timestep recalculation logic
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* previousNode = NULL;
  
  #if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
  // Debug: verify particle location
  if ((LocalCellNumber = PIC::Mesh::mesh->FindCellIndex(x, i, j, k, startNode, false)) == -1) {
      exit(__LINE__, __FILE__, "Error: cannot find the cell where the particle is located");
  }
  
  cell = startNode->block->GetCenterNode(LocalCellNumber);
  if (cell->Measure <= 0.0) {
      cout << "$PREFIX:" << __FILE__ << __LINE__ << endl;
      exit(__LINE__, __FILE__, "Error: the cell measure is not initialized");
  }
  #endif

  double maxAllowedDistance = 0.0;

  // consecutive surface interactions at (nearly) the same point (concave corners); limited below
  int nZeroLengthCutFaceInteractions = 0;
  const int nZeroLengthCutFaceInteractionsMax = 64;

  // Main integration loop
  while (MovingTimeFinished == false) {
      MovingLoop:
      
      #if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
      // Verify particle is in correct cell
      int iTemp, jTemp, kTemp;
      if (PIC::Mesh::mesh->FindCellIndex(x, iTemp, jTemp, kTemp, startNode, false) == -1) {
          exit(__LINE__, __FILE__, "Error: the cell is not found");
      }
      

  if (startNode->block == NULL) {
      //there is a problem with the particles: remove the particle
      if (_PIC_MOVER__UNKNOWN_ERROR_IN_PARTICLE_MOTION__STOP_EXECUTION_ == _PIC_MODE_OFF_) {
        double Rate;
        int spec;

        //debug info
        double s=dtTotal_init*Vector3D::Length(v);
        double l=0.0;

        for (int i=0;i<3;i++) {
          double t=startNode->xmax[i]-startNode->xmin[i];
          l+=t*t;
        }

        l=sqrt(l);

        spec=PIC::ParticleBuffer::GetI(ParticleData);

        if (s>l) {
          cout << "AMPS:: time step is too large: v*dt > block size: (" << s << "  > " << l << ") -- reduce time step (" << __LINE__ << "@" << __FILE__ << ")" <<endl;
        }


        Rate=startNode_init->block->GetLocalParticleWeight(spec)*PIC::ParticleBuffer::GetIndividualStatWeightCorrection(ptr)/
            startNode_init->block->GetLocalTimeStep(spec);

        PIC::Mover::Sampling::Errors::AddRemovedParticleData(Rate,spec,__LINE__,__FILE__);

        //remove the particle
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      }
      else exit(__LINE__,__FILE__,"Error: startNode->block == NULL");
  }


      #endif
      
      xminBlock = startNode->xmin;
      xmaxBlock = startNode->xmax;
      
      // Only recalculate dtMin if we moved to a new block or first iteration
      bool needRecalculateTimeStep = (previousNode != startNode);
      
      double blockSize[3];
      double minBlockSize;
      
      if (needRecalculateTimeStep) {
          // Calculate sub-timestep limited to 1/4 block size movement
          double maxDistance = 0.0;
          
          // Calculate block dimensions
          for (idim = 0; idim < 3; idim++) {
              blockSize[idim] = xmaxBlock[idim] - xminBlock[idim];
          }
          
          // Find maximum distance particle would travel in remaining time
          for (idim = 0; idim < 3; idim++) {
              double distance = fabs(v[idim] * dtTotal);
              if (distance > maxDistance) {
                  maxDistance = distance;
              }
          }
          
          // Limit timestep to ensure particle doesn't move more than one cell size
          // into the next block (first cell row/column of neighboring block)
          double cellSize[3];
          for (idim = 0; idim < 3; idim++) {
              cellSize[idim] = blockSize[idim] / ((idim == 0) ? _BLOCK_CELLS_X_ : 
                                                (idim == 1) ? _BLOCK_CELLS_Y_ : _BLOCK_CELLS_Z_);
          }
          
          // Calculate current particle position within the block (normalized coordinates)
          double particleBlockPosition[3];
          for (idim = 0; idim < 3; idim++) {
              particleBlockPosition[idim] = (x[idim] - xminBlock[idim]) / blockSize[idim];
              // Clamp to [0,1] range
              if (particleBlockPosition[idim] < 0.0) particleBlockPosition[idim] = 0.0;
              if (particleBlockPosition[idim] > 1.0) particleBlockPosition[idim] = 1.0;
          }
          
          // Maximum allowed distance from current particle location
          maxAllowedDistance = 0.0;

	  dtMin = dtTotal;
          MovingTimeFinished = true;

          for (idim = 0; idim < 3; idim++) {
              double distanceToBlockEdge, maxDistanceThisDir;
              
              if (v[idim] > 0.0) {
                  // Moving in positive direction - distance to max edge + one cell
                  distanceToBlockEdge = (1.0 - particleBlockPosition[idim]) * blockSize[idim];
                  maxDistanceThisDir = distanceToBlockEdge + cellSize[idim]/2.0;

		  double t=maxDistanceThisDir/v[idim];
		  if (dtMin>t) {
                    dtMin=t;
		    MovingTimeFinished=false;
		  }
              } else if (v[idim] < 0.0) {
                  // Moving in negative direction - distance to min edge + one cell
                  distanceToBlockEdge = particleBlockPosition[idim] * blockSize[idim];
                  maxDistanceThisDir = distanceToBlockEdge + cellSize[idim];

                  double t=-maxDistanceThisDir/v[idim];
                  if (dtMin>t) {
                    dtMin=t;
                    MovingTimeFinished=false;
                  }
              } else {
                  // Not moving in this direction
                  maxDistanceThisDir = 1e30; // Very large value
              }
              
              if (maxDistanceThisDir > maxAllowedDistance) {
                  maxAllowedDistance = maxDistanceThisDir;
              }
          }
          
	  #if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
	  if (isfinite(dtMin)==false) exit(__LINE__,__FILE__,"Error: non finite");
	  if (std::fpclassify(dtMin) == FP_SUBNORMAL) exit(__LINE__,__FILE__,"Error: non finite");
          #endif 
          
          // Store current node for next iteration
          previousNode = startNode;
      } else {
          // Use remaining time or distance limit, whichever is smaller
          double maxDistance = 0.0;
          for (idim = 0; idim < 3; idim++) {
              double distance = fabs(v[idim] * dtTotal);
              if (distance > maxDistance) {
                  maxDistance = distance;
              }
          }
          
          if (maxDistance > maxAllowedDistance) {
              // Still need to limit timestep
              double maxSpeed = 0.0;
              for (idim = 0; idim < 3; idim++) {
                  if (fabs(v[idim]) > maxSpeed) {
                      maxSpeed = fabs(v[idim]);
                  }
              }
              
              if (maxSpeed > 0.0) {
                  dtMin = maxAllowedDistance / maxSpeed;
                  MovingTimeFinished = false;
              } else {
                  dtMin = dtTotal;
                  MovingTimeFinished = true;
              }
          } else {
              dtMin = dtTotal;
              MovingTimeFinished = true;
          }

	  #if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
	  if (isfinite(dtMin)==false) exit(__LINE__,__FILE__,"Error: non finite");
          #endif 
      }
      
      // Reset intersection tracking
      ParticleIntersectionCode = _UNDEFINED_MIN_DT_INTERSECTION_CODE_;
      IntersectionFace = NULL;

      if (CutCell::nBoundaryTriangleFaces > 0) {
        PIC::Mesh::IrregularSurface::CutFaceAccessCounter::IncrementCounter();
      }

      
      // Store reference to last intersected face from previous cycle
      lastIntersectedTriangleFace_LastCycle = lastIntersectedTriangleFace;
      
      // Check intersection with triangulated surfaces
      double xLocalIntersectionFace[2], xIntersectionFace[3];

      #if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
      if (isfinite(dtMin)==false) exit(__LINE__,__FILE__,"Error: non finite");
      if (std::fpclassify(dtMin) == FP_SUBNORMAL) exit(__LINE__,__FILE__,"Error: non finite");
      #endif
      
      if ((startNode->FirstTriangleCutFace != NULL) ||
          (startNode->neibCutFaceListDescriptorList != NULL)) {
          CutCell::cTriangleFaceDescriptor *t;
          CutCell::cTriangleFace *TriangleFace;
          double TimeOfFlight;
          double xLocalIntersection[2], xIntersection[3];

          // Search both cut faces attached directly to this block and the
          // neighboring cut-face descriptors.  The simplified mover previously
          // inspected only startNode->FirstTriangleCutFace, which can miss a
          // triangulated-surface crossing close to a block boundary when the
          // relevant face is stored in a neighbor descriptor.  This mirrors the
          // more complete mover's two-pass cut-face scan.
          for (int ipass = 0; ipass < 2; ipass++) {
              cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>::cCutFaceListDescriptor *D;
              cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>::cCutFaceListDescriptor descTemp;

              switch (ipass) {
              case 0:
                  descTemp.next = NULL;
                  descTemp.node = startNode;
                  descTemp.FirstTriangleCutFace = startNode->FirstTriangleCutFace;
                  D = &descTemp;
                  break;
              case 1:
                  D = startNode->neibCutFaceListDescriptorList;
                  break;
              default:
                  D = NULL;
                  break;
              }

              for (; D != NULL; D = D->next) {
                  for (t = D->FirstTriangleCutFace; t != NULL; t = t->next) {
                      if ((TriangleFace = t->TriangleFace) != lastIntersectedTriangleFace) {
                          if (PIC::Mesh::IrregularSurface::CutFaceAccessCounter::IsFirstAccecssWithAccessCounterUpdate(TriangleFace) == true) {
                              if (TriangleFace->RayIntersection(x, v, TimeOfFlight, xLocalIntersection, xIntersection, PIC::Mesh::mesh->EPS) == true) {

                                  // Use the geometrically exact triangle-intersection time here.
                                  // The previous implementation multiplied TimeOfFlight by
                                  // (1.0-1.0E-5), but the particle position is later snapped
                                  // back onto the triangle using barycentric coordinates.
                                  // Therefore, shortening the time step did not keep the
                                  // particle outside the solid body; it only perturbed the
                                  // remaining integration time.  Robust separation from the
                                  // triangulated surface is now handled explicitly after the
                                  // boundary-condition callback by displacing the particle
                                  // along the outward face normal.

                                  // A face counts only when the particle moves into it (v.n<0), and also at
                                  // TimeOfFlight=0: a particle that starts on the surface and moves into the
                                  // body is reflected at once.  With TimeOfFlight>0 such a particle crossed the
                                  // surface undetected and moved through the body; a face the particle leaves
                                  // was reported as a hit (cut-surface mover test).
                                  if ((TimeOfFlight < dtMin) && (TimeOfFlight >= 0.0) &&
                                      (Vector3D::DotProduct(v, TriangleFace->ExternalNormal) < 0.0)) {
                                      // Check intersection acceptance flag (same logic as original)
                                      bool FaceIntersectionAccetanceFlag = true;

                                      if (FaceIntersectionAccetanceFlag == true) {
                                          dtMin = TimeOfFlight;
                                          IntersectionFace = t->TriangleFace;

                                          #if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
                                          if (isfinite(dtMin)==false) exit(__LINE__,__FILE__,"Error: non finite");
                                          if (std::fpclassify(dtMin) == FP_SUBNORMAL) exit(__LINE__,__FILE__,"Error: non finite");
                                          #endif

                                          memcpy(xLocalIntersectionFace, xLocalIntersection, 2 * sizeof(double));
                                          memcpy(xIntersectionFace, xIntersection, 3 * sizeof(double));

                                          ParticleIntersectionCode = _BOUNDARY_FACE_MIN_DT_INTERSECTION_CODE_;
                                          MovingTimeFinished = false;
                                      }
                                  }
                              }
                          }

                          #if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
                          if (isfinite(dtMin)==false) exit(__LINE__,__FILE__,"Error: non finite");
                          if (std::fpclassify(dtMin) == FP_SUBNORMAL) exit(__LINE__,__FILE__,"Error: non finite");
                          #endif
                      }
                  }
              }
          }
      }
      
      // Advance particle position (no acceleration)
      double xOriginal[3];
      memcpy(xOriginal, x, 3 * sizeof(double));

      #if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
      if (isfinite(dtMin)==false) exit(__LINE__,__FILE__,"Error: non finite");
      if (std::fpclassify(dtMin) == FP_SUBNORMAL) exit(__LINE__,__FILE__,"Error: non finite");
      #endif
      
      for (idim = 0; idim < 3; idim++) {
          x[idim] += dtMin * v[idim];
      }
      
      // Check if particle moved to a different block
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* potentialNewNode = PIC::Mesh::mesh->findTreeNode(x, startNode);
      
      // The faces of the blocks crossed by the sub-step are tested also when it ends outside of the domain
      // (potentialNewNode==NULL): the sub-step ends up to one cell beyond the block, and a face crossed in a neighbor
      // block before the sub-step left the domain was not seen (cut-surface mover test, stress mode: a fast particle
      // passed through the enclosing shell and was removed outside of the domain).
      if (potentialNewNode != startNode) {
          // Particle moved to a different block - need to check cut faces in new block
          double dtMinCutFace = dtMin; // Initialize with current dtMin
          bool foundCutFaceIntersection = false;
          
          // Check cut faces in the new block from original particle position.
          // Include neighbor descriptors for the same reason as above: a face
          // crossed near a block boundary may be accessible through the
          // neighboring cut-face list rather than FirstTriangleCutFace alone.
          // The step xOriginal -> x can pass through blocks other than startNode
          // and potentialNewNode, e.g. a diagonal step across a block edge or
          // corner.  A cut face crossed inside such an intermediate block is
          // listed only in that block: the cut-face lists hold the faces that
          // intersect the block itself, and the neighbor descriptor lists are
          // empty unless nCutFaceInformationCopyAttempts>0.  Testing only
          // potentialNewNode therefore let particles pass through the surface
          // into the body (CG tests: about 1 of 1e5 moves).  Test the cut faces
          // of every block crossed by the step; the face access counter keeps
          // each face from being tested twice.
          const int CrossedBlockTableLength=32;
          cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* CrossedBlockTable[CrossedBlockTableLength];
          int nCrossedBlocks=0;

          {
            const double speed=Vector3D::Length(v);
            const double stepLength=speed*dtMin;
            cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* WalkNode=startNode;
            double l[3],xWalk[3],s=0.0;

            if (speed>0.0) {
              for (idim=0;idim<3;idim++) l[idim]=v[idim]/speed,xWalk[idim]=xOriginal[idim];

              while (nCrossedBlocks<CrossedBlockTableLength-1) {
                double xExit[3],xExitLocal[2],xProbe[3],ds=0.0,probe;
                int nExitFace;
                cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* next=NULL;

                if (PIC::RayTracing::GetBlockExitPoint(WalkNode->xmin,WalkNode->xmax,xWalk,l,xExit,xExitLocal,nExitFace)==false) break;

                for (idim=0;idim<3;idim++) ds+=(xExit[idim]-xWalk[idim])*l[idim];
                s+=ds;
                if (s>=stepLength) break;

                //the block on the other side of the exit point
                probe=1.0E-6*(WalkNode->xmax[0]-WalkNode->xmin[0]);

                for (int itry=0;itry<4;itry++,probe*=100.0) {
                  for (idim=0;idim<3;idim++) xProbe[idim]=xExit[idim]+probe*l[idim];
                  next=PIC::Mesh::mesh->findTreeNode(xProbe,WalkNode);
                  if (next!=WalkNode) break;
                }

                if ((next==NULL)||(next==WalkNode)||(next==potentialNewNode)) break;

                bool listed=false;
                for (int i=0;i<nCrossedBlocks;i++) if (CrossedBlockTable[i]==next) listed=true;
                if (listed==false) CrossedBlockTable[nCrossedBlocks++]=next;

                WalkNode=next,s+=probe;
                memcpy(xWalk,xProbe,3*sizeof(double));
              }
            }
          }

          if (potentialNewNode != NULL) CrossedBlockTable[nCrossedBlocks++]=potentialNewNode;

          for (int iCrossedBlock=0;iCrossedBlock<nCrossedBlocks;iCrossedBlock++) {
            cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* CrossedNode=CrossedBlockTable[iCrossedBlock];

            if ((CrossedNode->FirstTriangleCutFace != NULL) ||
                (CrossedNode->neibCutFaceListDescriptorList != NULL)) {

                CutCell::cTriangleFaceDescriptor *t;
                CutCell::cTriangleFace *TriangleFace;
                double TimeOfFlight;
                double xLocalIntersection[2], xIntersection[3];

                for (int ipass = 0; ipass < 2; ipass++) {
                    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>::cCutFaceListDescriptor *D;
                    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>::cCutFaceListDescriptor descTemp;

                    switch (ipass) {
                    case 0:
                        descTemp.next = NULL;
                        descTemp.node = CrossedNode;
                        descTemp.FirstTriangleCutFace = CrossedNode->FirstTriangleCutFace;
                        D = &descTemp;
                        break;
                    case 1:
                        D = CrossedNode->neibCutFaceListDescriptorList;
                        break;
                    default:
                        D = NULL;
                        break;
                    }

                    for (; D != NULL; D = D->next) {
                        for (t = D->FirstTriangleCutFace; t != NULL; t = t->next) {
                            if ((TriangleFace = t->TriangleFace) != lastIntersectedTriangleFace) {
                                if (PIC::Mesh::IrregularSurface::CutFaceAccessCounter::IsFirstAccecssWithAccessCounterUpdate(TriangleFace) == true) {
                                    if (TriangleFace->RayIntersection(xOriginal, v, TimeOfFlight,
                                                                   xLocalIntersection, xIntersection,
                                                                   PIC::Mesh::mesh->EPS) == true) {

                                        // Use the exact geometric intersection time.  The
                                        // post-intersection outward-normal displacement below is
                                        // responsible for moving the particle safely away from the
                                        // triangulated surface.

                                        //only faces the particle moves into, also at TimeOfFlight=0 (see above)
                                        if ((TimeOfFlight < dtMinCutFace) && (TimeOfFlight >= 0.0) &&
                                            (Vector3D::DotProduct(v, TriangleFace->ExternalNormal) < 0.0)) {
                                            dtMinCutFace = TimeOfFlight;
                                            foundCutFaceIntersection = true;

                                            #if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
                                            if (isfinite(dtMinCutFace)==false) exit(__LINE__,__FILE__,"Error: non finite");
                                            if (std::fpclassify(dtMinCutFace) == FP_SUBNORMAL) exit(__LINE__,__FILE__,"Error: non finite");
                                            #endif

                                            // Update intersection data
                                            IntersectionFace = TriangleFace;
                                            memcpy(xLocalIntersectionFace, xLocalIntersection, 2 * sizeof(double));
                                            memcpy(xIntersectionFace, xIntersection, 3 * sizeof(double));
                                            ParticleIntersectionCode = _BOUNDARY_FACE_MIN_DT_INTERSECTION_CODE_;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
          
          }

          // If cut face intersection found, limit dtMin and recalculate position
          if (foundCutFaceIntersection) {
              dtMin = dtMinCutFace;
              MovingTimeFinished = false;
              
              // Recalculate particle position with limited dtMin
              for (idim = 0; idim < 3; idim++) {
                  x[idim] = xOriginal[idim] + dtMin * v[idim];
              }
          }
      }
      
      FirstBoundaryFlag = false;
      
      // Adjust remaining time
      dtTotal -= dtMin;
      
      // Reset lastIntersectedTriangleFace if not intersecting boundary face
      if (ParticleIntersectionCode != _BOUNDARY_FACE_MIN_DT_INTERSECTION_CODE_) {
          lastIntersectedTriangleFace = NULL;

          #if _PIC_PARTICLE_MOVER__FORCE_INTEGRTAION_MODE_ == _PIC_PARTICLE_MOVER__FORCE_INTEGRTAION_MODE__ON_
          double accl[3];
	  int spec;

	  spec=PIC::ParticleBuffer::GetI(ParticleData);
          _PIC_PARTICLE_MOVER__TOTAL_PARTICLE_ACCELERATION_(accl,spec,ptr,x,v,startNode);

	  for (int idim=0;idim<3;idim++) {
  	    v[idim]+=accl[idim]*dtMin;

            #if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
            if (isfinite(v[idim])==false) exit(__LINE__,__FILE__,"Error: non finite");
            if (std::fpclassify(v[idim]) == FP_SUBNORMAL) exit(__LINE__,__FILE__,"Error: non finite");
            #endif
            #endif
	  }
      }
      
      // Handle triangulated surface intersections
      if (ParticleIntersectionCode == _BOUNDARY_FACE_MIN_DT_INTERSECTION_CODE_) {
          const double xLocalEPS = 1.0E-5;

          // Hits at TimeOfFlight=0 are processed (see above): several of them follow each other in a concave corner.
          // Their number is limited, so that a particle that round-off keeps between faces cannot loop forever.
          if (dtMin*Vector3D::Length(v) <= PIC::Mesh::mesh->EPS) {
              if (++nZeroLengthCutFaceInteractions > nZeroLengthCutFaceInteractionsMax) {
                  PIC::ParticleBuffer::DeleteParticle(ptr);
                  return _PARTICLE_LEFT_THE_DOMAIN_;
              }
          }
          else nZeroLengthCutFaceInteractions = 0;

          // Recalculate intersection point using local coordinates
          for (idim = 0; idim < 2; idim++) {
              if (xLocalIntersectionFace[idim] < xLocalEPS) {
                  xLocalIntersectionFace[idim] = xLocalEPS;
              }
              if (xLocalIntersectionFace[idim] > 1.0 - xLocalEPS) {
                  xLocalIntersectionFace[idim] = 1.0 - xLocalEPS;
              }
          }
          
          if (xLocalIntersectionFace[0] + xLocalIntersectionFace[1] > 1.0 - xLocalEPS) {
              double c = (1.0 - xLocalEPS) / (xLocalIntersectionFace[0] + xLocalIntersectionFace[1]);
              xLocalIntersectionFace[0] *= c;
              xLocalIntersectionFace[1] *= c;
          }
          
          // Update particle position to intersection point
          for (idim = 0; idim < 3; idim++) {
              x[idim] = IntersectionFace->x0Face[idim] + 
                       xLocalIntersectionFace[0] * IntersectionFace->e0[idim] +
                       xLocalIntersectionFace[1] * IntersectionFace->e1[idim];
          }
          
          // Apply boundary condition procedure
          int code;
          newNode = PIC::Mesh::mesh->findTreeNode(x, startNode);

          // The face normal is assumed to point from the triangulated body into
          // the computational domain.  A particle that has just hit the surface
          // should leave the boundary-condition callback with v dot n > 0.
          // Keep the pointer visible outside of this block because the optional
          // NASTRAN inside-domain check below also needs the same normal.
          double *surfaceNormal = IntersectionFace->ExternalNormal;
          double *surfacePoint  = IntersectionFace->x0Face;

          // Use a normalized copy of the face normal for velocity correction and
          // position displacement.  ExternalNormal is expected to be normalized,
          // but normalizing here makes the numerical guard independent of that
          // assumption and prevents displacement distances from being scaled by
          // a non-unit normal.
          double surfaceNormalUnit[3];
          double surfaceNormalLength2 =
              surfaceNormal[0] * surfaceNormal[0] +
              surfaceNormal[1] * surfaceNormal[1] +
              surfaceNormal[2] * surfaceNormal[2];

          if (surfaceNormalLength2 <= 0.0) {
              PIC::ParticleBuffer::DeleteParticle(ptr);
              return _PARTICLE_LEFT_THE_DOMAIN_;
          }

          double surfaceNormalLength = sqrt(surfaceNormalLength2);
          for (idim = 0; idim < 3; idim++) {
              surfaceNormalUnit[idim] = surfaceNormal[idim] / surfaceNormalLength;
          }

          // Remember the incoming normal velocity for diagnostics/debugging.
          // A normal impact from outside the body usually has v dot n < 0.
          // The value is not used to decide the post-collision correction: the
          // physically important condition after the callback is simply that the
          // particle must be moving into the computational domain.
          double dot_product_init =
              v[0] * surfaceNormalUnit[0] +
              v[1] * surfaceNormalUnit[1] +
              v[2] * surfaceNormalUnit[2];
          (void)dot_product_init;

          code = (ProcessTriangleCutFaceIntersection != NULL) ?
                 ProcessTriangleCutFaceIntersection(ptr, x, v, IntersectionFace, newNode) :
                 _PARTICLE_DELETED_ON_THE_FACE_;

          if (code == _PARTICLE_DELETED_ON_THE_FACE_) {
              PIC::ParticleBuffer::DeleteParticle(ptr);
              return _PARTICLE_LEFT_THE_DOMAIN_;
          }

          // Numerical guard against particles slipping into the body.
          //
          // The intersection point is reconstructed above from barycentric
          // coordinates, i.e. it lies exactly on the triangle plane to within
          // floating-point precision.  If the particle is reinserted at that
          // location, subsequent roundoff in FindCellIndex(), findTreeNode(),
          // or a repeated RayIntersection() call can classify it as being just
          // inside the triangulated body.  The previous code tried to avoid this
          // by shortening TimeOfFlight, but that did not help because the point
          // was later snapped back onto the face.
          //
          // The robust procedure is:
          //   1. require the post-interaction normal velocity to be outward;
          //   2. move the particle a small, geometry-scaled distance along the
          //      outward face normal;
          //   3. update the AMR node using the displaced position.
          //
          // Only the normal component of velocity is corrected.  Flipping the
          // full velocity vector changes tangential motion and can create
          // nonphysical scattering, especially for grazing impacts.
          double blockScale = 0.0;
          // Node bounds are stored with _MESH_DIMENSION_ entries.  Velocities
          // and cut-face normals are three-component vectors, so their loops
          // below intentionally remain three-dimensional.
          for (idim = 0; idim < _MESH_DIMENSION_; idim++) {
              double s = startNode->xmax[idim] - startNode->xmin[idim];
              if (s > blockScale) blockScale = s;
          }

          // Floating point roundoff scales with the local geometry.  Combine a
          // mesh-level epsilon with a machine-precision scale so the displacement
          // is large enough to break numerical ties with the triangle plane but
          // still tiny compared with a block/cell size.  The explicit double
          // precision epsilon avoids introducing a new header dependency here.
          const double doubleRoundoff = 2.2204460492503131e-16;
          double surfaceEPS = 10.0 * PIC::Mesh::mesh->EPS;
          double roundoffEPS = 64.0 * doubleRoundoff * blockScale;
          if (surfaceEPS < roundoffEPS) surfaceEPS = roundoffEPS;

          double vNormal =
              v[0] * surfaceNormalUnit[0] +
              v[1] * surfaceNormalUnit[1] +
              v[2] * surfaceNormalUnit[2];

          if (vNormal <= 0.0) {
              // Reflect only the inward normal component.  This makes v dot n
              // positive while preserving the tangential velocity components.
              for (idim = 0; idim < 3; idim++) {
                  v[idim] -= 2.0 * vNormal * surfaceNormalUnit[idim];
              }

              vNormal =
                  v[0] * surfaceNormalUnit[0] +
                  v[1] * surfaceNormalUnit[1] +
                  v[2] * surfaceNormalUnit[2];
          }

          // If the boundary-condition callback produced a nearly tangent
          // velocity, add the smallest useful outward normal component.  This
          // prevents the same face from being hit again immediately due to
          // roundoff, without changing the particle speed at a macroscopic level.
          if (vNormal <= 0.0) {
              double speed = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
              double vNormalFloor = 64.0 * doubleRoundoff * speed;

              if (vNormalFloor < 0.0) vNormalFloor = 0.0;

              for (idim = 0; idim < 3; idim++) {
                  v[idim] += (vNormalFloor - vNormal) * surfaceNormalUnit[idim];
              }
          }

          // Calculate signed distance from the reconstructed point to the local
          // triangle plane.  Positive distance means the point is already outside
          // the body.  Zero or negative distance is unsafe because the same point
          // can be classified as inside after roundoff.
          double normalDotPosition = 0.0;
          for (idim = 0; idim < 3; idim++) {
              normalDotPosition += (x[idim] - surfacePoint[idim]) * surfaceNormalUnit[idim];
          }

          if (normalDotPosition < surfaceEPS) {
              double displacementDistance = surfaceEPS - normalDotPosition;

              for (idim = 0; idim < 3; idim++) {
                  x[idim] += displacementDistance * surfaceNormalUnit[idim];
              }
          }

          // Double-check using domain boundary function if available
          #if _PIC_CONTROL_PARTICLE_INSIDE_NASTRAN_SURFACE_ == _PIC_MODE_ON_
          if (CutCell::CheckPointInsideDomain(x, CutCell::BoundaryTriangleFaces,
                                            CutCell::nBoundaryTriangleFaces,
                                            false, 0.0 * PIC::Mesh::mesh->EPS) == false) {
              // The local face-normal displacement should be sufficient for a
              // consistently oriented closed surface.  If the global inside/outside
              // test still fails, try a few progressively larger displacements
              // before deleting the particle.  This protects against roundoff near
              // triangle edges/vertices and avoids leaving a particle inside the
              // solid body.
              bool recoveredOutsideDomain = false;

              for (int nSurfaceRecoveryStep = 0; nSurfaceRecoveryStep < 4; nSurfaceRecoveryStep++) {
                  double extraDisplacement = pow(2.0, nSurfaceRecoveryStep) * surfaceEPS;

                  for (idim = 0; idim < 3; idim++) {
                      x[idim] += extraDisplacement * surfaceNormalUnit[idim];
                  }

                  if (CutCell::CheckPointInsideDomain(x, CutCell::BoundaryTriangleFaces,
                                                    CutCell::nBoundaryTriangleFaces,
                                                    false, 0.0 * PIC::Mesh::mesh->EPS) == true) {
                      recoveredOutsideDomain = true;
                      break;
                  }
              }

              if (recoveredOutsideDomain == false) {
                  PIC::ParticleBuffer::DeleteParticle(ptr);
                  return _PARTICLE_LEFT_THE_DOMAIN_;
              }
          }
          #endif

          // Save the intersected face and update node after the outward
          // displacement.  The next iteration may skip this face only after the
          // particle has been moved away from the triangle plane.
          lastIntersectedTriangleFace = IntersectionFace;
          startNode = PIC::Mesh::mesh->findTreeNode(x, startNode);
          
          if (startNode == NULL) {
              // Particle moved outside computational domain
              PIC::ParticleBuffer::DeleteParticle(ptr);
              return _PARTICLE_LEFT_THE_DOMAIN_;
          }
      }
      else {
          // Check if particle moved outside current block
          bool particleOutsideBlock = false;
          for (idim = 0; idim < 3; idim++) {
              if (x[idim] < xminBlock[idim] || x[idim] > xmaxBlock[idim]) {
                  particleOutsideBlock = true;
                  break;
              }
          }
          
          if (particleOutsideBlock) {
              // Find new node containing the particle
              newNode = PIC::Mesh::mesh->findTreeNode(x, startNode);
              
              if (newNode == NULL) {
                  // Particle left computational domain - delete it
                  PIC::ParticleBuffer::DeleteParticle(ptr);
                  return _PARTICLE_LEFT_THE_DOMAIN_;
              }
              
              // Update to new block
              startNode = newNode;
          }
      }
  } // End of main while loop

  #if _PIC_CONTROL_PARTICLE_INSIDE_NASTRAN_SURFACE_ == _PIC_MODE_ON_
  // Final safety guard before reinserting the particle into AMR cell lists.
  // This catches any rare case where a particle ends the mover step inside the
  // triangulated solid body without the last sub-step being classified as a
  // boundary-face hit.  Do not silently insert such a particle into a valid
  // mesh cell, because it can then continue propagating inside the body.
  if (CutCell::CheckPointInsideDomain(x, CutCell::BoundaryTriangleFaces,
                                    CutCell::nBoundaryTriangleFaces,
                                    false, 0.0 * PIC::Mesh::mesh->EPS) == false) {
      PIC::ParticleBuffer::DeleteParticle(ptr);
      return _PARTICLE_LEFT_THE_DOMAIN_;
  }
  #endif
  
  // Final particle placement
  if ((LocalCellNumber = PIC::Mesh::mesh->FindCellIndex(x, i, j, k, startNode, false)) == -1) {
      exit(__LINE__, __FILE__, "Error: cannot find the cell where the particle is located");
  }
  
  if (startNode->block == NULL) {
      //there is a problem with the particles: remove the particle
      if (_PIC_MOVER__UNKNOWN_ERROR_IN_PARTICLE_MOTION__STOP_EXECUTION_ == _PIC_MODE_OFF_) {
        double Rate;
	int spec;

	//debug info 
	double s=dtTotal_init*Vector3D::Length(v);
	double l=0.0;

        for (int i=0;i<3;i++) {
	  double t=startNode->xmax[i]-startNode->xmin[i];
          l+=t*t;
	}

        l=sqrt(l);	

	spec=PIC::ParticleBuffer::GetI(ParticleData);
	
	if (s>l) {
	  cout << "AMPS:: time step is too large: v*dt > block size: (" << s << "  > " << l << ") -- reduce time step (" << __LINE__ << "@" << __FILE__ << ")" <<endl;
	}


        Rate=startNode_init->block->GetLocalParticleWeight(spec)*PIC::ParticleBuffer::GetIndividualStatWeightCorrection(ptr)/
            startNode_init->block->GetLocalTimeStep(spec);

        PIC::Mover::Sampling::Errors::AddRemovedParticleData(Rate,spec,__LINE__,__FILE__);

        //remove the particle
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      }
      else exit(__LINE__,__FILE__,"Error: startNode->block == NULL");
  }
  
  PIC::Mesh::cDataBlockAMR *block = startNode->block;
  
  // Update particle data
  PIC::ParticleBuffer::SetV(v, ParticleData);
  PIC::ParticleBuffer::SetX(x, ParticleData);
  
  // Link particle into cell list (thread-safe)
  #if _PIC_MOVER__MPI_MULTITHREAD_ == _PIC_MODE_ON_
  PIC::ParticleBuffer::SetPrev(-1, ParticleData);
  
  long int tempFirstCellParticle = atomic_exchange(
      block->tempParticleMovingListTable + i + _BLOCK_CELLS_X_ * (j + _BLOCK_CELLS_Y_ * k), ptr);
  PIC::ParticleBuffer::SetNext(tempFirstCellParticle, ParticleData);
  
  if (tempFirstCellParticle != -1) {
      PIC::ParticleBuffer::SetPrev(ptr, tempFirstCellParticle);
  }
  
  #elif _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
  long int tempFirstCellParticle, *tempFirstCellParticlePtr;
  
  tempFirstCellParticlePtr = block->tempParticleMovingListTable + 
                            i + _BLOCK_CELLS_X_ * (j + _BLOCK_CELLS_Y_ * k);
  tempFirstCellParticle = (*tempFirstCellParticlePtr);
  
  PIC::ParticleBuffer::SetNext(tempFirstCellParticle, ParticleData);
  PIC::ParticleBuffer::SetPrev(-1, ParticleData);
  
  if (tempFirstCellParticle != -1) {
      PIC::ParticleBuffer::SetPrev(ptr, tempFirstCellParticle);
  }
  *tempFirstCellParticlePtr = ptr;
  
  #elif _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable* ThreadTempParticleMovingData = 
      block->GetTempParticleMovingListMultiThreadTable(omp_get_thread_num(), i, j, k);
  
  PIC::ParticleBuffer::SetNext(ThreadTempParticleMovingData->first, ParticleData);
  PIC::ParticleBuffer::SetPrev(-1, ParticleData);
  
  if (ThreadTempParticleMovingData->last == -1) {
      ThreadTempParticleMovingData->last = ptr;
  }
  if (ThreadTempParticleMovingData->first != -1) {
      PIC::ParticleBuffer::SetPrev(ptr, ThreadTempParticleMovingData->first);
  }
  ThreadTempParticleMovingData->first = ptr;
  #endif
  
  #if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
  cell = startNode->block->GetCenterNode(LocalCellNumber);
  if ((cell->Measure <= 0.0) && (startNode->Thread == PIC::Mesh::mesh->ThisThread)) {
      cout << "$PREFIX:" << __FILE__ << __LINE__ << endl;
      exit(__LINE__, __FILE__, "Error: the cell measure is not initialized");
  }
  #endif
  
  return _PARTICLE_MOTION_FINISHED_;
}

//==============================================================================
// CommitTempParticleMovingListsToFirstCellParticleTable()
//------------------------------------------------------------------------------
// In AMPS, when particles are created/moved in a thread-safe way, they are often
// first pushed into block->tempParticleMovingListTable[cell] (possibly using
// atomic_exchange). Before any MPI particle exchange, these temporary per-cell
// lists must be *committed* into the regular per-cell list heads
// block->FirstCellParticleTable[cell].
//
// IMPORTANT:
//   The example you provided (from pic_mover.cpp) does:
//       FirstCellParticleTable[cell] = tempParticleMovingListTable[cell];
//       tempParticleMovingListTable[cell] = -1;
//   That is correct in the mover because FirstCellParticleTable has been
//   effectively "emptied/swapped" before moving, so assignment does not lose
//   particles.
//
//   For a general injection routine (or any place where FirstCellParticleTable
//   may already contain particles), we must **CONCATENATE**:
//       NewHead = tempHead
//       tail(tempHead)->next = oldHead
//       oldHead->prev = tail(tempHead)
//       FirstCellParticleTable[cell] = NewHead
//       tempParticleMovingListTable[cell] = -1
//
// This function follows the mover’s “update particle lists” pattern:
//   - First commits boundary-layer blocks owned by other threads (thread!=ThisThread)
//   - Then commits this thread’s local BlockTable blocks
//==============================================================================

void PIC::Mover::CommitTempParticleMovingListsToFirstCellParticleTable() {
  using Node_t  = cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
  using Block_t = PIC::Mesh::cDataBlockAMR;

  Node_t *node;
  Block_t *block;

  // For OpenMP partitioning (same scheme used in mover). If not in an OpenMP
  // parallel region, these default to 0/1 and the modulo filters pass all nodes.
  int this_thread_id = 0;
  int thread_id_table_size = 1;

#if defined(_OPENMP)
  // Safe even if OpenMP is enabled but we are not inside a parallel region:
  // omp_get_num_threads() returns 1 and omp_get_thread_num() returns 0.
  this_thread_id = omp_get_thread_num();
  thread_id_table_size = omp_get_num_threads();
#endif

#if _PIC_MOVER__MPI_MULTITHREAD_ != _PIC_MODE_ON_ && _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  // OpenMP build: there is no block->tempParticleMovingListTable (see cDataBlockAMR in pic.h);
  // each OpenMP thread stages its particles in its own {first,last} list per cell
  // (GetTempParticleMovingListMultiThreadTable). Link every non-empty thread list in front
  // of the cell's existing list, exactly as update_openmp() in MoveParticles() does, and
  // reset it. With _PIC_TEMP_PARTICLE_LIST_MODE__SHARED_ all threads map to one list, which
  // the first pass commits and resets.
  auto commit_block = [&](Block_t* b) {
    if (b == NULL) return;

    for (int k = 0; k < _BLOCK_CELLS_Z_; ++k) for (int j = 0; j < _BLOCK_CELLS_Y_; ++j) for (int i = 0; i < _BLOCK_CELLS_X_; ++i) {
      long int* head = b->FirstCellParticleTable + i + _BLOCK_CELLS_X_ * (j + _BLOCK_CELLS_Y_ * k);

      for (int thread_OpenMP = 0; thread_OpenMP < PIC::nTotalThreadsOpenMP; ++thread_OpenMP) {
        PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable* staged =
          b->GetTempParticleMovingListMultiThreadTable(thread_OpenMP, i, j, k);

        if (staged->last != -1) {
          PIC::ParticleBuffer::SetPrev(-1, staged->first);              // the staged head stays a head
          PIC::ParticleBuffer::SetNext(*head, staged->last);           // last->next = existing head
          if (*head != -1) PIC::ParticleBuffer::SetPrev(staged->last, *head);  // existing head->prev = last
          *head = staged->first;
        }

        staged->first = -1;
        staged->last = -1;
      }
    }
  };
#else
  auto commit_block = [&](Block_t* b) {
    if (b == NULL) return;

    const int nCells = _BLOCK_CELLS_X_ * _BLOCK_CELLS_Y_ * _BLOCK_CELLS_Z_;
    for (int icell = 0; icell < nCells; ++icell) {
      long int tempHead = b->tempParticleMovingListTable[icell];
      if (tempHead == -1) continue;

      long int firstHead = b->FirstCellParticleTable[icell];

      // Ensure the temp list head is marked as a head (prev = -1)
      PIC::ParticleBuffer::SetPrev(-1, tempHead);

      if (firstHead == -1) {
        // Fast path: destination is empty
        b->FirstCellParticleTable[icell] = tempHead;
        b->tempParticleMovingListTable[icell] = -1;
        continue;
      }

      // Find tail of temp list
      long int tail = tempHead;
      while (true) {
        PIC::ParticleBuffer::byte* p = PIC::ParticleBuffer::GetParticleDataPointer(tail);
        long int nxt = PIC::ParticleBuffer::GetNext(p);
        if (nxt == -1) break;
        tail = nxt;
      }

      // Concatenate: tempList + existingList
      PIC::ParticleBuffer::SetNext(firstHead, tail);     // tail->next = firstHead
      PIC::ParticleBuffer::SetPrev(tail, firstHead);     // firstHead->prev = tail
      b->FirstCellParticleTable[icell] = tempHead;       // new head

      // Clear temp head
      b->tempParticleMovingListTable[icell] = -1;
    }
  };
#endif

  // --------------------------------------------------------------------------
  // 1) Commit boundary-layer blocks owned by other threads (same as mover)
  // --------------------------------------------------------------------------
  Node_t** DomainBoundaryLayerNodesList = PIC::Mesh::mesh->DomainBoundaryLayerNodesList;
  const int ThisThread = PIC::ThisThread;

  for (int thread = 0; thread < PIC::Mesh::mesh->nTotalThreads; ++thread) {
    if (thread == ThisThread) continue;

    node = DomainBoundaryLayerNodesList[thread];
    int node_cnt = 0;

    for (; node != NULL; node = node->nextNodeThisThread, ++node_cnt) {
      if (node_cnt % thread_id_table_size != this_thread_id) continue;
      if ((block = node->block) == NULL) continue;
      commit_block(block);
    }
  }

  // --------------------------------------------------------------------------
  // 2) Commit this thread’s local blocks (BlockTable)
  // --------------------------------------------------------------------------
  Node_t** BlockTable = PIC::DomainBlockDecomposition::BlockTable;
  const int nlocal_blocks = PIC::DomainBlockDecomposition::nLocalBlocks;

  for (int iblock = 0; iblock < nlocal_blocks; ++iblock) {
    if (iblock % thread_id_table_size != this_thread_id) continue;

    node = BlockTable[iblock];
    if (node == NULL) continue;
    if ((block = node->block) == NULL) continue;

    commit_block(block);
  }
}
