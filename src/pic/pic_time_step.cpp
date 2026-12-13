#include "ecsim/periodic_openmp.h"
#include "ecsim/bounded_openmp.h"
#include "ecsim/bounded_composite_nodal.h"
//the file contains parts of PIC::TimeStep

#include <dirent.h>
#include <errno.h>

#include "pic.h"
#include "global.h"
#include "PhotolyticReactions.h"
#ifdef AMPS_LINKED_COCHAIN_PUSH
#include "ecsim/linked_particle_fields.h"
#endif
#if _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_ && _MESH_DIMENSION_ == 3
#include "ecsim/amr_policies.h"
#include "ecsim/gauss_correction.h"
#include "ecsim/insulating_body_charge.h"
#include "ecsim/sphere_particle_boundary.h"
#endif
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
#include "ecsim/gc_surface_loss.h"
#include "ecsim/gc_inlet.h"
#endif

void PIC::TimeStepInternal::PrintTimeStep() {
  using namespace PIC;

  if (ThisThread==0) {
    static int InteractionCouinter=0;
    time_t TimeValue=time(NULL);
    tm *ct=localtime(&TimeValue);

    if ((SamplingMode!=_DISABLED_SAMPLING_MODE_)&&(SamplingMode!=_TEMP_DISABLED_SAMPLING_MODE_)) {
      printf("$PREFIX: (%i/%i %i:%i:%i), Iteration: %i  (current sample length:%ld, %ld iterations to the next output)\n",ct->tm_mon+1,ct->tm_mday,ct->tm_hour,ct->tm_min,ct->tm_sec,InteractionCouinter,RequiredSampleLength,RequiredSampleLength-CollectingSampleCounter);
    }
    else {
      printf("$PREFIX: (%i/%i %i:%i:%i), Iteration: %i  (sampling is disabled)\n",ct->tm_mon+1,ct->tm_mday,ct->tm_hour,ct->tm_min,ct->tm_sec,InteractionCouinter);
    }

    InteractionCouinter++;
  }
}


//===============================================================================================
//recover the sampling data from the sampling data restart file, print the TECPLOT files and quit
void PIC::TimeStepInternal::RecoverSamplingDataRestart() {
  static bool RestartFileReadFlag=false;

  if (RestartFileReadFlag==false) {
    RestartFileReadFlag=true;

    //prepare the list of the files/speces which data fille be revobered and saved
    list<pair<string,list<int> > > SampledDataRecoveryTable;

    if (Restart::SamplingData::DataRecoveryManager==NULL) {
      //no user-defined fucntion to create the 'SampledDataRecoveringTable' is provided
      pair<string,list<int> > Table;

      for (int s=0;s<PIC::nTotalSpecies;s++) Table.second.push_back(s);

      Table.first=Restart::SamplingData::RestartFileName;
      SampledDataRecoveryTable.push_back(Table);
    }
    else Restart::SamplingData::DataRecoveryManager(SampledDataRecoveryTable,Restart::SamplingData::minReadFileNumber,Restart::SamplingData::maxReadFileNumber);

    //iterate through SampledDataRecoveryTable
    list<pair<string,list<int> > >::iterator RecoveryEntry;

    for (RecoveryEntry=SampledDataRecoveryTable.begin();RecoveryEntry!=SampledDataRecoveryTable.end();RecoveryEntry++) {
      Restart::SamplingData::Read(RecoveryEntry->first.c_str());
      MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

      for (list<int>::iterator s=RecoveryEntry->second.begin();s!=RecoveryEntry->second.end();s++) {
        char ChemSymbol[40];

        PIC::MolecularData::GetChemSymbol(ChemSymbol,*s);

        // Restart names originate outside this routine and need not leave
        // room in a fixed PIC string buffer for the recovered-file suffix.
        // Build the complete name dynamically so no valid input is silently
        // truncated or allowed to overrun a command buffer.
        const std::string fname="RECOVERED."+RecoveryEntry->first+"."+
          ChemSymbol+".s="+std::to_string(*s)+".dat";
        PIC::Mesh::mesh->outputMeshDataTECPLOT(fname.c_str(),*s);

        //preplot the recovered file if needed
        if (Restart::SamplingData::PreplotRecoveredData==true) {
          // preplot is intentionally still launched through the legacy shell
          // interface.  Dynamic storage removes the former 2000-byte command
          // ceiling while retaining the established invocation semantics.
          const std::string cmd="preplot "+fname;
          if (system(cmd.c_str())==-1) exit(__LINE__,__FILE__,"Error: system failed");
        }
      }
    }

    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

    if (_PIC_RECOVER_SAMPLING_DATA_RESTART_FILE__EXECUTION_MODE_ == _PIC_RECOVER_SAMPLING_DATA_RESTART_FILE__EXECUTION_MODE__STOP_) {
      if (PIC::ThisThread==0) {
        printf("The sampled data from restart file/files\n");
        for (RecoveryEntry=SampledDataRecoveryTable.begin();RecoveryEntry!=SampledDataRecoveryTable.end();RecoveryEntry++) printf("%s\n",RecoveryEntry->first.c_str());
        printf("is successfully recoved. Execution is complete. See you later :-)\n");
      }

      MPI_Finalize();
      exit(EXIT_SUCCESS);
    }
  }
}


//===============================================================================================
//recover the particle data restart file
void PIC::TimeStepInternal::ReadParticleDataRestartFile() {
  static bool RestartFileReadFlag=false;

  using namespace PIC;

  if (RestartFileReadFlag==false) {
    RestartFileReadFlag=true;

    Restart::ReadParticleData(Restart::recoverParticleDataRestartFileName);
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  }
}

//===============================================================================================
//save the particle data restart file
void PIC::TimeStepInternal::SaveParticleRestartFile() {
  static long int IterationCounter=0;
  static int saveRestartFileCounter=0;
  
  using namespace PIC;

  IterationCounter++;

  if (IterationCounter%Restart::ParticleRestartAutosaveIterationInterval==0) {
    char fname[_MAX_STRING_LENGTH_PIC_];

    if (Restart::ParticleDataRestartFileOverwriteMode==true) sprintf(fname,"%s",Restart::saveParticleDataRestartFileName);
    else sprintf(fname,"%s.restart=%i",Restart::saveParticleDataRestartFileName,saveRestartFileCounter);

    Restart::SaveParticleData(fname);
    saveRestartFileCounter++;

    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  }
}

//===============================================================================================
//simulate particle collisions
void PIC::TimeStepInternal::ParticleCollisions(double &ParticleCollisionTime) {
  SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);
  ParticleCollisionTime=MPI_Wtime();

  if (_PIC_LOGGER_MODE_==_PIC_MODE_ON_) {
    PIC::Debugger::LoggerData.erase();
    PIC::Debugger::logger.func_enter(__LINE__,"PIC::TimeStep()",&PIC::Debugger::LoggerData,0,_PIC_LOGGER_TIME_LIMIT_);
  }
  
  switch (_PIC__PARTICLE_COLLISION_MODEL_) {
  case _PIC__PARTICLE_COLLISION_MODEL__NTC_:
    PIC::MolecularCollisions::ParticleCollisionModel::ntc();
    break;
    
  case _PIC__PARTICLE_COLLISION_MODEL__MF_:
    PIC::MolecularCollisions::ParticleCollisionModel::mf();
    break;
    
  case _PIC__PARTICLE_COLLISION_MODEL__USER_DEFINED_:
    exit(__LINE__,__FILE__,"Error: the option is not implemented");
    break;
    
  default:  
    exit(__LINE__,__FILE__,"Error: the option is not implemented");
  }

  if (_PIC_LOGGER_MODE_==_PIC_MODE_ON_) {
    PIC::Debugger::logger.func_exit();
  }

  ParticleCollisionTime=MPI_Wtime()-ParticleCollisionTime;
}



//===============================================================================================
//injection boundary conditions
void PIC::TimeStepInternal::ParticleInjectionBC(double &InjectionBoundaryTime) {
  InjectionBoundaryTime=MPI_Wtime();

  //inject particle through the domain's boundaries
  SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);

  PIC::BC::InjectionBoundaryConditions();

  //inject particles into the volume of the domain
  #if _PIC_VOLUME_PARTICLE_INJECTION_MODE_ == _PIC_VOLUME_PARTICLE_INJECTION_MODE__ON_
  if (PIC::VolumeParticleInjection::nRegistratedInjectionProcesses!=0) PIC::BC::nTotalInjectedParticles+=PIC::VolumeParticleInjection::InjectParticle();
  #endif

  //call a user-defined injection function
  if (PIC::BC::UserDefinedParticleInjectionFunction!=NULL) {
    SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);
    PIC::BC::nTotalInjectedParticles+=PIC::BC::UserDefinedParticleInjectionFunction();
  }

  //the extra injection process by the exosphere model (src/models/exosphere)
  if (BC::ExosphereModelExtraInjectionFunction!=NULL) {
    SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);
    PIC::BC::nTotalInjectedParticles+=BC::ExosphereModelExtraInjectionFunction();
  }

  InjectionBoundaryTime=MPI_Wtime()-InjectionBoundaryTime;
}


//===============================================================================================
//initialization at the first call of PIC::TimeStep()
void PIC::TimeStepInternal::Init() {
  if (_SIMULATION_TIME_STEP_MODE_ != _SINGLE_GLOBAL_TIME_STEP_) exit(__LINE__,__FILE__,"Error: the option is only implemented for single global time step");

  if (PIC::Sampling::SampleTimeInterval<0) exit(__LINE__,__FILE__,"Error: the sample time interval is negative");

  if (PIC::ParticleWeightTimeStep::GetGlobalTimeStep(0)<0) {
    exit(__LINE__,__FILE__,"Error: the global time step is negative");
  }
  else {
    PIC::RequiredSampleLength=(long int)(PIC::Sampling::SampleTimeInterval/PIC::ParticleWeightTimeStep::GetGlobalTimeStep(0)+0.5);

    if (PIC::RequiredSampleLength==0) {
      char msg[600];
      sprintf(msg,"Error: the required sample length is 0, PIC::Sampling::SampleTimeInterval:%e, PIC::ParticleWeightTimeStep::GetGlobalTimeStep(0):%e", PIC::Sampling::SampleTimeInterval,PIC::ParticleWeightTimeStep::GetGlobalTimeStep(0));
      exit(__LINE__,__FILE__,msg);
    }

    if (PIC::ThisThread==0) printf("PIC::RequiredSampleLength is set to %ld \n", PIC::RequiredSampleLength);
  } 
}

//===============================================================================================
//sampling of the particle properties and creating an output file
void PIC::TimeStepInternal::Sampling(double &SamplingTime) {

  using namespace PIC;

  if ((SamplingMode==_DISABLED_SAMPLING_MODE_)||(SamplingMode==_TEMP_DISABLED_SAMPLING_MODE_)) {
    SamplingTime=0.0;

    return;
  }

  SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);
  SamplingTime=MPI_Wtime();

  if ((_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_) && 
      (_PIC_DEBUGGER_MODE__SAMPLING_BUFFER_VALUE_RANGE_CHECK_ == _PIC_DEBUGGER_MODE__VARIABLE_VALUE_RANGE_CHECK_ON_)) {
    Sampling::CatchOutLimitSampledValue();
  }

  timing_start("PT::Sampling");
  PIC::Sampling::Sampling();
  timing_stop("PT::Sampling");


  SamplingTime=MPI_Wtime()-SamplingTime;
}


//===============================================================================================
//Background atmosphere model
void PIC::TimeStepInternal::BackgroundAtmosphereModel(double& BackgroundAtmosphereCollisionTime) {
  SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);
  BackgroundAtmosphereCollisionTime=MPI_Wtime();

  using namespace PIC;
 
  #if _PIC_BACKGROUND_ATMOSPHERE_MODE_ == _PIC_BACKGROUND_ATMOSPHERE_MODE__ON_
  #if _PIC_BACKGROUND_ATMOSPHERE__COLLISION_MODEL_ == _PIC_BACKGROUND_ATMOSPHERE__COLLISION_MODEL__PARTICLE_COLLISIONS_
  MolecularCollisions::BackgroundAtmosphere::CollisionProcessor();
  #elif _PIC_BACKGROUND_ATMOSPHERE__COLLISION_MODEL_ == _PIC_BACKGROUND_ATMOSPHERE__COLLISION_MODEL__STOPPING_POWER_
  MolecularCollisions::BackgroundAtmosphere::StoppingPowerProcessor();
  #else
  exit(__LINE__,__FILE__,"Error: the option is unknown");
  #endif //_PIC_BACKGROUND_ATMOSPHERE__COLLISION_MODEL_
  #endif

  BackgroundAtmosphereCollisionTime=MPI_Wtime()-BackgroundAtmosphereCollisionTime;
}


//===============================================================================================
//Simulate photolytic reactions 
void PIC::TimeStepInternal::PhtolyticReactions(double &PhotoChemistryTime) {
  SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);
  PhotoChemistryTime=MPI_Wtime();

  ChemicalReactions::PhotolyticReactions::ExecutePhotochemicalModel();

  PhotoChemistryTime=MPI_Wtime()-PhotoChemistryTime;
  RunTimeSystemState::CumulativeTiming::PhotoChemistryTime+=PhotoChemistryTime;
}

//===============================================================================================
//Simulate photolytic reactions
void PIC::TimeStepInternal::ElectronImpactIonizationReactions(double &ElectronImpactIonizationTime) {
  SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);
  ElectronImpactIonizationTime=MPI_Wtime();

  ChemicalReactions::ElectronImpactIonizationReactions::ExecuteElectronImpactIonizationModel();

  ElectronImpactIonizationTime=MPI_Wtime()-ElectronImpactIonizationTime;
  RunTimeSystemState::CumulativeTiming::ElectronImpactIonizationTime+=ElectronImpactIonizationTime;
}


//===============================================================================================
//perform user-define processing of the model particles
void PIC::TimeStepInternal::UserDefinedParticleProcessing(double& UserDefinedParticleProcessingTime) {
  SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);
  UserDefinedParticleProcessingTime=MPI_Wtime();

  PIC::UserParticleProcessing::Processing();

  UserDefinedParticleProcessingTime=MPI_Wtime()-UserDefinedParticleProcessingTime;
}

//===============================================================================================
//check particle lists
void PIC::TimeStepInternal::CheckParticleLists() {
  SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);

  switch (_PIC_PARTICLE_LIST_ATTACHING_) {
  case _PIC_PARTICLE_LIST_ATTACHING_FL_SEGMENT_:
    PIC::FieldLine::CheckParticleList(); 
    break;

  case _PIC_PARTICLE_LIST_ATTACHING_NODE_: 
    PIC::ParticleBuffer::CheckParticleList();
    break;
  default:
    exit(__LINE__,__FILE__,"Error: the option is unknown");
  }
}

//===============================================================================================
//execution track specific to the default model setting
void PIC::TimeStepInternal::ExecutionTrackDefault(double& ParticleMovingTime,double& ParticleExchangeTime) {
  if (_PIC_LOGGER_MODE_==_PIC_MODE_ON_) {
    Debugger::LoggerData.erase();
    Debugger::logger.func_enter(__LINE__,"PIC::TimeStepInternal::ExecutionTrackDefault()",&Debugger::LoggerData,0,_PIC_LOGGER_TIME_LIMIT_);
  }

  if (_PIC_LOGGER_MODE_==_PIC_MODE_ON_) {
    PIC::Debugger::LoggerData.erase();
    sprintf(PIC::Debugger::LoggerData.msg,"PIC::TimeStepInternal::ExecutionTrackDefault)): call particle mover");
    PIC::Debugger::logger.add_data_point(__LINE__,&PIC::Debugger::LoggerData);
  }

  ParticleMovingTime=MPI_Wtime();
  PIC::Mover::MoveParticles();

  if (_PIC_LOGGER_MODE_==_PIC_MODE_ON_) {
    PIC::Debugger::LoggerData.erase();
    sprintf(PIC::Debugger::LoggerData.msg,"PIC::TimeStepInternal::ExecutionTrackDefault)): call exange particle procedure");
    PIC::Debugger::logger.add_data_point(__LINE__,&PIC::Debugger::LoggerData);
  }

  if (_PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_ON_) {
    PIC::BC::ExternalBoundary::Periodic::ExchangeParticles();
  }

  ParticleMovingTime=MPI_Wtime()-ParticleMovingTime;

  // Keep the existing particle-splitting policy in one place.  Flux-resampling
  // builds call it only after every trajectory continuation is complete;
  // otherwise a generic splitter could copy a non-zero remainder marker and
  // unintentionally duplicate an unfinished crossing.
  auto ApplyParticleSplitting=[]() {
    switch (PIC::ParticleSplitting::Mode) {
    case PIC::ParticleSplitting::_disactivated:
      break;
    case PIC::ParticleSplitting::_VelocityShift:
      PIC::ParticleSplitting::Split::SplitWithVelocityShift(
          PIC::ParticleSplitting::particle_num_limit_min,
          PIC::ParticleSplitting::particle_num_limit_max);
      break;
    case PIC::ParticleSplitting::_Scatter:
      PIC::ParticleSplitting::Split::Scatter(
          PIC::ParticleSplitting::particle_num_limit_min,
          PIC::ParticleSplitting::particle_num_limit_max);
      break;
    default:
      exit(__LINE__,__FILE__,"Error: the particle-splitting option is unknown");
    }
  };

  SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);

  const bool physicalTraceContinuation=PIC::Mover::ForceCutSurface::IsStorageRegistered();
#if _PIC_LOCAL_TIME_STEP_FLUX_RESAMPLING_MODE_ == _PIC_MODE_ON_
  const bool useContinuation=true;
#else
  const bool useContinuation=physicalTraceContinuation;
#endif
  if(useContinuation) {
  // Physical-seconds tracing and the older flux-fraction algorithm share
  // ONLY the collective ownership/exchange schedule. Their state and weight
  // semantics remain separate; registration refuses simultaneous activation.
  auto CountPending=[&]() {return physicalTraceContinuation ?
      PIC::Mover::ForceCutSurface::CountPending():
      PIC::Mover::CountLocalTimeStepContinuationParticles();};
  auto MovePending=[&]() {return physicalTraceContinuation ?
      PIC::Mover::ForceCutSurface::MoveContinuations():
      PIC::Mover::MoveParticlesWithLocalTimeStepContinuation();};
  // One MPI exchange is insufficient when a particle's remaining interval can
  // cross more than one ownership boundary.  First transfer the particles
  // stopped by the main mover to their owning ranks.  Every continuation sweep
  // then advances only unfinished particles and *always* performs a subsequent
  // ownership exchange before testing for another sweep.  The unconditional
  // post-move exchange is essential: a continuation can finish (marker == 0)
  // inside a remote boundary-layer block.  Testing only positive markers before
  // that exchange would strand the completed particle on the sending rank.
  // Collisions, chemistry, and sampling remain outside this loop, so a physical
  // trajectory is completed exactly once per AMPS iteration.
  ParticleExchangeTime=0.0;
  long int globalPendingParticles=0;
  long int continuationSweep=0;
  const long int maximumContinuationSweeps=physicalTraceContinuation ?
      PIC::Mover::ForceCutSurface::Settings.MaximumSubsteps:1000000;

  if (PIC::Mover::LocalTimeStepFluxDiagnostic.Enabled) {
    const long int localInitialPending=
        CountPending();
    MPI_Allreduce(&localInitialPending,&PIC::Mover::LocalTimeStepFluxDiagnostic.
        InitialPendingParticleCount,1,MPI_LONG,MPI_SUM,
        MPI_GLOBAL_COMMUNICATOR);
  }

  double segmentStart=MPI_Wtime();
  PIC::Parallel::ExchangeParticleData();
  ParticleExchangeTime+=MPI_Wtime()-segmentStart;

  if (PIC::Mover::LocalTimeStepFluxDiagnostic.Enabled) {
    const long int localPostExchangePending=
        CountPending();
    MPI_Allreduce(&localPostExchangePending,
        &PIC::Mover::LocalTimeStepFluxDiagnostic.
            FirstPostExchangePendingParticleCount,
        1,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  }

  do {
    segmentStart=MPI_Wtime();
    MovePending();
    ParticleMovingTime+=MPI_Wtime()-segmentStart;

    // MoveParticlesWithLocalTimeStepContinuation() may place either unfinished
    // or already-completed particles in a remote boundary-layer block.  Flush
    // both classes to their owner before counting continuation markers.
    segmentStart=MPI_Wtime();
    PIC::Parallel::ExchangeParticleData();
    ParticleExchangeTime+=MPI_Wtime()-segmentStart;

    const long int localPendingParticles=
        CountPending();
    segmentStart=MPI_Wtime();
    MPI_Allreduce(&localPendingParticles,&globalPendingParticles,1,MPI_LONG,
        MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    ParticleExchangeTime+=MPI_Wtime()-segmentStart;

    continuationSweep++;
    if (PIC::Mover::LocalTimeStepFluxDiagnostic.Enabled) {
      PIC::Mover::LocalTimeStepFluxDiagnostic.ContinuationSweepCount=
          continuationSweep;
      PIC::Mover::LocalTimeStepFluxDiagnostic.FinalPendingParticleCount=
          globalPendingParticles;
      if (globalPendingParticles>PIC::Mover::LocalTimeStepFluxDiagnostic.
          MaximumPendingParticleCount)
        PIC::Mover::LocalTimeStepFluxDiagnostic.
            MaximumPendingParticleCount=globalPendingParticles;
    }
    if (globalPendingParticles>0 &&
        continuationSweep>=maximumContinuationSweeps) {
      exit(__LINE__,__FILE__,
          "local-timestep particle continuation did not terminate");
    }
  }
  while (globalPendingParticles>0);

  ApplyParticleSplitting();

  // At this point no particle is staged in a remote boundary block and every
  // positive remainder marker has been consumed, so the usual list checker
  // sees the same completed state as in a legacy one-exchange iteration.
  if ((_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_)&&
      (_CUDA_MODE_ == _OFF_)) {
    CheckParticleLists();
  }
  } else {
  // Preserve the historical ordering for every build that did not explicitly
  // request local-timestep flux resampling.
  ApplyParticleSplitting();

  if ((_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_)&&
      (_CUDA_MODE_ == _OFF_)) {
    CheckParticleLists();
  }

  ParticleExchangeTime=MPI_Wtime();
  if (_PIC_FIELD_LINE_MODE_==_PIC_MODE_ON_) {
    if (PIC::FieldLine::FieldLinesAll!=NULL) {
      PIC::ParallelFieldLines::ExchangeFieldLineParticles();
    }
    else exit(__LINE__,__FILE__,"Error: field lines are not allocated");
  }
  else {
    PIC::Parallel::ExchangeParticleData();
  }
  ParticleExchangeTime=MPI_Wtime()-ParticleExchangeTime;
  }

  if (_PIC_LOGGER_MODE_==_PIC_MODE_ON_) {
    Debugger::logger.func_exit();
  }
}

  

//===============================================================================================
//execution track specific to the ECSIM field solver
void PIC::TimeStepInternal::ExecutionTrackFieldSolverECSIM(double& ParticleMovingTime,double& ParticleExchangeTime,double& FieldSolverTime) {

  //if the periodeic boundary conditions are in use -> exchange particles between 'real' and 'ghost' blocks

  using namespace PIC;

  ParticleMovingTime=0.0,ParticleExchangeTime=0.0,FieldSolverTime=0.0;

#if _PIC_FIELD_SOLVER_MODE_ != _PIC_FIELD_SOLVER_MODE__OFF_

#if _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_ && _MESH_DIMENSION_ == 3
  FieldSolver::Electromagnetic::ECSIM::AMRPolicies::CheckBeforeStep();
#endif

  auto FIELD_SOLVER_Task3 = [=] {
    PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicOpenMP::Site site("task3");
    PIC::BC::ExternalBoundary::Periodic::ExchangeParticles();
    PIC::Parallel::UpdateGhostBlockData();
  };

  //#if _CUDA_MODE_ == _OFF_ 
  FIELD_SOLVER_Task3();
  // #else 
  //exit(__LINE__,__FILE__,"Error: not implemented");
  //#endif


  //update elecrtic and magnetic fields
  // #if _PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__OFF_
  //do nothing
  // #else
  SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);
  FieldSolverTime=MPI_Wtime();

  auto FIELD_SOLVER_Task4 = [=] () {
    switch (_PIC_FIELD_SOLVER_MODE_) {
    case _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_:
#ifdef AMPS_LINKED_COCHAIN_PUSH
      if (auto advance=FieldSolver::Electromagnetic::ECSIM::LinkedAdvance::step) {
        advance();
        break;
      }
#endif
      FieldSolver::Electromagnetic::ECSIM::TimeStep();
      break;
    default:
      exit(__LINE__,__FILE__,"Error: unknown value of _PIC_FIELD_SOLVER_MODE_");
    }
  };

  //#if _CUDA_MODE_ == _OFF_ 
  FIELD_SOLVER_Task4();
  FieldSolverTime=MPI_Wtime()-FieldSolverTime;
  //#else 
  //exit(__LINE__,__FILE__,"Error: not implemented");
  //#endif


  //#if _PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  ParticleMovingTime=MPI_Wtime();
  PIC::FieldSolver::Electromagnetic::ECSIM::CumulativeTiming::ParticleMoverTime.Start();

#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  PIC::FieldSolver::Electromagnetic::ECSIM::SurfaceLoss::BeginStep();
#endif

  auto FIELD_SOLVER_Task5 = [=] () {
    namespace Hybrid=PIC::FieldSolver::Electromagnetic::ECSIM::BoundedOpenMP;
    Hybrid::Timer timing(Hybrid::Phase::Move);
#if _MESH_DIMENSION_ == 3 && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
    PIC::FieldSolver::Electromagnetic::ECSIM::SphereParticleBoundary::BeginSweep();
#endif
    Hybrid::pushing=Hybrid::Hybrid();
    if (Hybrid::pushing) Hybrid::actualMoverWorkers=0;
    PIC::Mover::MoveParticles();
    Hybrid::pushing=false;
    if (Hybrid::verifyMove) Hybrid::verifyMove();
    if (Hybrid::afterMove) Hybrid::afterMove();
#if _MESH_DIMENSION_ == 3 && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
    PIC::FieldSolver::Electromagnetic::ECSIM::SphereParticleBoundary::EndSweep();
#endif
  };

  //#if _CUDA_MODE_ == _OFF_ 
  FIELD_SOLVER_Task5();
#ifdef AMPS_LINKED_COCHAIN_PUSH
  // Both constrained paths lend a midpoint E and old B to Lapenta2017
  // only during this push. Particle buffer slots can be reused afterward.
  if (FieldSolver::Electromagnetic::ECSIM::LinkedAdvance::step ||
      FieldSolver::Electromagnetic::ECSIM::NativeAMR::Enabled())
    PIC::Mover::LinkedParticleFields::sample=nullptr;
#endif
  //#else 
  //exit(__LINE__,__FILE__,"Error: not implemented");
  //#endif

#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_ && _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
  PIC::FieldSolver::Electromagnetic::ECSIM::Inlet::RunBeforeParticleExchange();
#endif
  ParticleMovingTime=MPI_Wtime()-ParticleMovingTime;

  //check the consistence of the particles lists
  if ((_PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_)&&(_CUDA_MODE_ == _OFF_)) {
    PIC::ParticleBuffer::CheckParticleList();
  }

  //syncronize processors and exchange particle data
  SetExitErrorCode(__LINE__,_PIC__EXIT_CODE__LAST_FUNCTION__PIC_TimeStep_);
  ParticleExchangeTime=MPI_Wtime();


  //#if _CUDA_MODE_ == _OFF_ 
  PIC::Parallel::ExchangeParticleData();
  //#else 
  //exit(__LINE__,__FILE__,"Error: not implemented");
  //#endif

  PIC::FieldSolver::Electromagnetic::ECSIM::CumulativeTiming::ParticleMoverTime.UpdateTimer();
  ParticleExchangeTime=MPI_Wtime()-ParticleExchangeTime;

  auto FIELD_SOLVER_Task6 = [=] () {
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_ && _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
    PIC::FieldSolver::Electromagnetic::ECSIM::Inlet::ResolveAfterParticleExchange();
#endif
    if (_PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_OFF_ ) { 
      if (PIC::FieldSolver::Electromagnetic::ECSIM::setParticle_BC!=NULL) {
        PIC::FieldSolver::Electromagnetic::ECSIM::setParticle_BC();
      }
    }

#if _MESH_DIMENSION_ == 3
    if (PIC::FieldSolver::Electromagnetic::ECSIM::DoDivECorrection && PIC::FieldSolver::Electromagnetic::ECSIM::GaussCorrection::Enabled())
      exit(__LINE__,__FILE__,"Gauss: dual correction before legacy displacement");
#endif
    if (PIC::FieldSolver::Electromagnetic::ECSIM::DoDivECorrection)
      PIC::FieldSolver::Electromagnetic::ECSIM::divECorrection();
  };

  //#if _CUDA_MODE_ == _OFF_ 
  FIELD_SOLVER_Task6();
  //#else 
  //exit(__LINE__,__FILE__,"Error: not implemented");
  //#endif


  if (_PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_ON_ ) { 
    auto FIELD_SOLVER_Task7 = [=] () {
      PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicOpenMP::Site site("post-push-wrap");
      PIC::BC::ExternalBoundary::Periodic::ExchangeParticles();
    };

    //#if _CUDA_MODE_ == _OFF_ 
    FIELD_SOLVER_Task7();
    //#else
    //exit(__LINE__,__FILE__,"Error: not implemented");
    //#endif
  }


  auto FIELD_SOLVER_Task8 = [=] () {
#if _MESH_DIMENSION_ == 3
    // Physical impacts and both particle exchanges have finished. Finalize
    // signed charge at impact sites, then resolve any artificial displacement
    // before Jhat and M are assembled for the following Maxwell solve.
    namespace ECSIM=PIC::FieldSolver::Electromagnetic::ECSIM;
    if (ECSIM::InsulatingBodyCharge::Enabled()) {
      ECSIM::BoundedOpenMP::Timer timing(ECSIM::BoundedOpenMP::Phase::ChargeComplete);
      ECSIM::InsulatingBodyCharge::CompleteStep();
    }
    if (ECSIM::GaussCorrection::Enabled()) ECSIM::GaussCorrection::AfterExchange();
#endif
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
    PIC::FieldSolver::Electromagnetic::ECSIM::SurfaceLoss::PrintStepIfRequested();
#endif
#ifdef AMPS_LINKED_COCHAIN_PUSH
    if (FieldSolver::Electromagnetic::ECSIM::NativeAMR::Enabled())
      FieldSolver::Electromagnetic::ECSIM::NativeAMR::Finish();
    if (FieldSolver::Electromagnetic::ECSIM::LinkedAdvance::step) {
      if (auto finish=FieldSolver::Electromagnetic::ECSIM::LinkedAdvance::afterExchange) finish();
#if _MESH_DIMENSION_ == 3
      // Finalize this push's work and transport before inserting children.
      // The next linked solve builds its response directly from owner lists.
      FieldSolver::Electromagnetic::ECSIM::AMRPolicies::AfterExchange();
#endif
      return;
    }
#endif
#if _MESH_DIMENSION_ == 3 && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
    // Native ECSIM caches the deposit for the following solve. Inserting
    // children after this call would let the push and matrix see different
    // particle populations, even if total charge and kinetic energy match.
    FieldSolver::Electromagnetic::ECSIM::AMRPolicies::AfterExchange();
#endif
    PIC::FieldSolver::Electromagnetic::ECSIM::UpdateJMassMatrix();
  };

  //#if _CUDA_MODE_ == _OFF_
  // Return disjoint durations. PIC::TimeStep owns the cumulative counters.
  // The solve and the following step's deposit belong to the field timer.
  const double depositStart=MPI_Wtime();
  FIELD_SOLVER_Task8();
  FieldSolverTime+=MPI_Wtime()-depositStart;
  //#else 
  //exit(__LINE__,__FILE__,"Error: not implemented");
  //#endif


  PIC::CPLR::FLUID::iCycle++;
  {// Output

    //#if _CUDA_MODE_ == _ON_
    //exit(__LINE__,__FILE__,"Error: not implemented");
    //#endif

    double timeNow = PIC::ParticleWeightTimeStep::GlobalTimeStep[0]*PIC::CPLR::FLUID::iCycle;    
    if (PIC::ThisThread==0) printf("pic.cpp timeNow:%e,iCycle:%ld\n",timeNow,PIC::CPLR::FLUID::iCycle);
    PIC::CPLR::FLUID::write_output(timeNow);
    PIC::CPLR::FLUID::check_max_mem_usage();
    PIC::FieldSolver::Electromagnetic::ECSIM::CumulativeTiming::Print();

  }

  // #endif
  //if the periodeic boundary conditions are in use -> exchange new values of the electric and magnetic fields between 'real' and 'ghost' blocks/
  //  #if _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_

  //#if _CUDA_MODE_ == _ON_
  //exit(__LINE__,__FILE__,"Error: not implemented");
  //#endif

  PIC::Parallel::ProcessBlockBoundaryNodes(); 

  //  #endif

#endif //_PIC_FIELD_SOLVER_MODE_
}
