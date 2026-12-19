//$Id$


#include "pic.h"
#include "constants.h"
#include "../models/surface/Surface.h"

#include <stdio.h>
#include <stdlib.h>
#include <vector>
#include <string>
#include <list>
#include <math.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <time.h>
#include <iostream>
#include <iostream>
#include <fstream>
#include <time.h>

#include <sys/time.h>
#include <sys/resource.h>


#include "meshAMRcutcell.h"
#include "cCutBlockSet.h"
#include "FacetForces.h"
#include "OrbiterMaterialInput.h"
#include "OrbiterRuntimeInput.h"
#include "PlateScatteringTest.h"

//The path of an output file in the AMPS output directory. PIC::OutputDataFileDirectory can hold up to
//_MAX_STRING_LENGTH_PIC_-1 characters, more than the fixed char buffers the paths used to be written into
//with sprintf (GCC -Wformat-overflow). A std::string cannot overflow; the file names are unchanged.
static std::string OutputFilePath(const char *name) {
  return std::string(PIC::OutputDataFileDirectory)+"/"+name;
}

double BulletLocalResolution(double *x) {
  int idim;
  double res,r;



return  ((fabs(x[0])<100.0)||(x[1]*x[1]+x[2]*x[2]<40.0*40.0)) ? 5.0 : 100.0;

  r=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);

  if (r<0.5) res=10.0;
  else if (res<5.0) res=0.24;
  else res=10.0;

  return res;
}



namespace ParticleSurfaceInterationModel {
  //diffuse re-emission from the walls at 293 K: the flux-weighted half-range Maxwellian (Surface::DiffuseReflection;
  //until 2026-11 a full Maxwellian was sampled and the particles with v.n<=0 were rejected, which gives the density, not
  //the flux, distribution: <v.n> was 1/sqrt(pi) instead of sqrt(pi)/2 times sqrt(2kT/m))
  int COPS(long int ptr,double* xInit,double* vInit,CutCell::cTriangleFace *TriangleCutFace,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode) {
    const double Twall=293.0;

    Surface::DiffuseReflection::Reemit(vInit,Twall,PIC::ParticleBuffer::GetI(ptr),TriangleCutFace);
    return _PARTICLE_REJECTED_ON_THE_FACE_; 
  }

  //the same for the CYCNSS spacecraft: the faces with the attribute 8 are at 373 K, the others at 323 K
  int ParticleSurfaceInteraction_CYCNSS(long int ptr,double* xInit,double* vInit,CutCell::cTriangleFace *TriangleCutFace,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode) {
    double Twall=50.0+273.0;

    if (TriangleCutFace->attribute==8) Twall=100.0+273.0;

    Surface::DiffuseReflection::Reemit(vInit,Twall,PIC::ParticleBuffer::GetI(ptr),TriangleCutFace);
    return _PARTICLE_REJECTED_ON_THE_FACE_;
  }
}


//the drag-coefficient test (MakefileTest/Table, test/Sphere-drag-coefficient): one case of the runtime input
//(input/test/sphere-drag-coefficient.in, "amps -i FILE -case NAME") is simulated: the free stream about the sphere with
//the gas-surface interaction model of the case (Surface::ParticleInteractionProcessor). The run ends at the first output
//after run.iterations iterations; the drag coefficient of that last sample, its statistical standard deviation and the
//input are written to PT/plots/drag-coefficient-test.dat (compared with the independent free-molecular value by
//srcOrbiter/test/sphere_drag_check.py).
namespace DragCoefficientTest {
  int ParticleSurfaceInteractionProcessor_TEST(long int ptr,double* xInit,double* vInit,CutCell::cTriangleFace *TriangleCutFace,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode) {
    return Surface::ParticleInteractionProcessor(ptr,xInit,vInit,TriangleCutFace,startNode);
  }

  void Execute() {
    int LastDataOutputFileNumber=-1,nTotalIterations=Orbiter::RuntimeInput::nTotalIterations;

    if (Orbiter::RuntimeInput::Loaded==false) exit(__LINE__,__FILE__,"Error: the drag-coefficient test requires the runtime input (amps -i FILE -case NAME)");
    //Any number of species (change 1b): the drag coefficient uses the total upstream mass density, and the force record
    //(ForceRecord.h) gives the force of every species. The nightly sphere check itself (srcOrbiter/test/sphere_drag_check.py)
    //accepts one species only, so the nightly test stays a single-species build.

    PIC::DataOutputFileNumber=0;

    //time step: the run ends at the first output after nTotalIterations iterations
    for (long int niter=0;;niter++) {
      PIC::TimeStep();

      if ((PIC::DataOutputFileNumber!=0)&&(PIC::DataOutputFileNumber!=LastDataOutputFileNumber)) {
        if (niter>nTotalIterations) break;

        PIC::RequiredSampleLength*=2;
        if (PIC::RequiredSampleLength>1000) PIC::RequiredSampleLength=1000;


        LastDataOutputFileNumber=PIC::DataOutputFileNumber;
        if (PIC::Mesh::mesh->ThisThread==0) cout << "The new sample length is " << PIC::RequiredSampleLength << endl;
      }

      if (PIC::Mesh::mesh->ThisThread==0) {
        time_t TimeValue=time(NULL);
        tm *ct=localtime(&TimeValue);

        printf(": (%i/%i %i:%i:%i), Iteration: %ld  (case %s, current sample length:%ld, %ld interations to the next output)\n",ct->tm_mon+1,ct->tm_mday,ct->tm_hour,ct->tm_min,ct->tm_sec,niter,Orbiter::RuntimeInput::SelectedCase.c_str(),PIC::RequiredSampleLength,PIC::RequiredSampleLength-PIC::CollectingSampleCounter);
      }
    }

    //output the particle statistics for the nightly tests
    PIC::RunTimeSystemState::GetMeanParticleMicroscopicParameters(OutputFilePath("test_Orbiter.dat").c_str());

    //the result of the case: the input and the drag coefficient of the last sample
    if (PIC::ThisThread==0) {
      FILE *fout=fopen(OutputFilePath("drag-coefficient-test.dat").c_str(),"w");
      if (fout==NULL) exit(__LINE__,__FILE__,"Error: cannot open the test result file");

      std::string gsi=Surface::RuntimeInput::Describe();

      fprintf(fout,"# The drag-coefficient test (srcOrbiter/main.cpp, DragCoefficientTest): input and result of one case\n");
      fprintf(fout,"%s",Orbiter::RuntimeInput::Describe().c_str());
      if (Orbiter::Materials::Enabled()) {
        fprintf(fout,"material_configuration=%s\n",Orbiter::Materials::ConfigurationJson().c_str());
      }
      else {
        for (int s=0;s<PIC::nTotalSpecies;s++) fprintf(fout,"model[%s]=%s\n",PIC::MolecularData::GetChemSymbol(s),Surface::Model::Name(Surface::Model::Selected[s]));
        fprintf(fout,"wall_temperature_k=%.9e\n",Surface::Temperature::Isothremal::Temp);
        fprintf(fout,"%s",Surface::RuntimeInput::ParameterLines().c_str());
        for (size_t i=0,j;i<gsi.size();i=j+1) {
          j=gsi.find('\n',i);
          if (j==std::string::npos) j=gsi.size();
          fprintf(fout,"# %s\n",gsi.substr(i,j-i).c_str());
        }
      }
      fprintf(fout,"mpi_processes=%i\n",PIC::nTotalThreads);
      fprintf(fout,"projection_area_m2=%.9e\n",Orbiter::Sampling::DragCoefficient::LastProjectionArea);
      fprintf(fout,"sample_length=%ld\n",Orbiter::Sampling::DragCoefficient::LastSampleLength);
      fprintf(fout,"hits=%ld\n",Orbiter::Sampling::DragCoefficient::LastnHits);
      fprintf(fout,"Cd=%.9e\n",Orbiter::Sampling::DragCoefficient::LastCd);
      fprintf(fout,"sigma_Cd=%.9e\n",Orbiter::Sampling::DragCoefficient::LastCdSigma);
      fclose(fout);

      printf("$PREFIX: drag-coefficient test, case %s: Cd=%e, statistical standard deviation %e\n",Orbiter::RuntimeInput::SelectedCase.c_str(),
          Orbiter::Sampling::DragCoefficient::LastCd,Orbiter::Sampling::DragCoefficient::LastCdSigma);
    }

    MPI_Finalize();
    cout << "End of the run:" << PIC::nTotalSpecies << endl;

    exit(EXIT_SUCCESS); 
  }
}  


//add to a face data value: atomically when the OpenMP threads of the hybrid mode can update the same face
inline void AddToFaceData(double *p,double x) {
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  #pragma omp atomic
#endif
  *p+=x;
}

int SurfaceBoundaryCondition(long int ptr,double* xInit,double* vInit,CutCell::cTriangleFace *TriangleCutFace,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode) {
  double dt,c,vInitUnchanged[3],ParticleWeight,RateFactor,mass;
  int code,spec;

  spec=PIC::ParticleBuffer::GetI(ptr);
  mass=PIC::MolecularData::GetMass(spec);
  ParticleWeight=startNode->block->GetLocalParticleWeight(spec)*PIC::ParticleBuffer::GetIndividualStatWeightCorrection(ptr); 

  memcpy(vInitUnchanged,vInit,3*sizeof(double));

  // The opt-in material wall selects its kernel using the actual face hit by
  // the mover. Momentum and energy are still sampled by this common callback,
  // including later hits by the same particle on a different material.
  if (Orbiter::Materials::Enabled()) {
    Orbiter::Materials::Reflect(spec,vInit,TriangleCutFace);
    code=_PARTICLE_REJECTED_ON_THE_FACE_;
  }
  else code=_ORBITER__PARTICLE_SURFACE_INTERACTION_PROCESSOR_(ptr,xInit,vInit,TriangleCutFace,startNode);

  //check for adsorption of the particle on teh face 
  if (code==_PARTICLE_DELETED_ON_THE_FACE_) {
    if (_ORBITER_ADSORPTION_MODEL__MODE_ == _ORBITER_ADSORPTION_MODEL__MODE__OFF_) {
      exit(__LINE__,__FILE__,"Error: with the surrent settings only refrection on the surface is permitted. Change the model settings");
    }

    //the particle has been adsorbed on the surface
    vInit[0]=0.0,vInit[1]=0.0,vInit[2]=0.0;  //this is needed to calculating of the momentum transfer to the surface

    //update the adsorption flux
    #if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
    double *p=TriangleCutFace->UserData.AdsorptionFlux;

    #pragma omp atomic
    p[spec]+=ParticleWeight;

    #else
    TriangleCutFace->UserData.AdsorptionFlux[spec]+=ParticleWeight;
    #endif
  }


  //sample the energy and momentum transfer rates: one code for the MPI and the hybrid (MPI+OpenMP) modes. Each OpenMP
  //thread adds to its own element of the drag sums (they are summed in Orbiter::Sampling::DragCoefficient::
  //PrintOutputFile()), and the face data are updated atomically. Until 2026-11 the hybrid mode had its own copy with
  //the opposite sign of the momentum and twice the energy.
  dt=startNode->block->GetLocalTimeStep(spec);
  RateFactor=mass*ParticleWeight/dt; 

  int thread=0;
  double dp[3],de,dpProjection=0.0,speed;

#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  thread=omp_get_thread_num();
#elif _COMPILATION_MODE_ != _COMPILATION_MODE__MPI_
  exit(__LINE__,__FILE__,"Error: the option is unknown");
#endif

  Orbiter::Sampling::DragCoefficient::Flux[thread]+=ParticleWeight/dt;
  Orbiter::Sampling::DragCoefficient::ModelParticleCounter[thread]++;

  //the rate of the momentum gain by the orbiter's surface: -(v_out-v_in) m w/dt
  for (int idim=0;idim<3;idim++) dp[idim]=-(vInit[idim]-vInitUnchanged[idim])*RateFactor;

  Orbiter::Sampling::DragCoefficient::dpX[thread]+=dp[0];
  AddToFaceData(TriangleCutFace->UserData.MomentumTransferRateX+spec,dp[0]/TriangleCutFace->SurfaceArea);

  Orbiter::Sampling::DragCoefficient::dpY[thread]+=dp[1];
  AddToFaceData(TriangleCutFace->UserData.MomentumTransferRateY+spec,dp[1]/TriangleCutFace->SurfaceArea);

  Orbiter::Sampling::DragCoefficient::dpZ[thread]+=dp[2];
  AddToFaceData(TriangleCutFace->UserData.MomentumTransferRateZ+spec,dp[2]/TriangleCutFace->SurfaceArea);

  //the squared contribution to the drag (along the upstream flow) for its statistical uncertainty
  speed=sqrt(Orbiter::UpstreamBC::Velocity[0]*Orbiter::UpstreamBC::Velocity[0]+Orbiter::UpstreamBC::Velocity[1]*Orbiter::UpstreamBC::Velocity[1]+
      Orbiter::UpstreamBC::Velocity[2]*Orbiter::UpstreamBC::Velocity[2]);

  if (speed>0.0) {
    for (int idim=0;idim<3;idim++) dpProjection+=dp[idim]*Orbiter::UpstreamBC::Velocity[idim]/speed;
    Orbiter::Sampling::DragCoefficient::dpProjection2[thread]+=dpProjection*dpProjection;
  }

  //the per-species sums (change 1b, Orbiter.h): the same contribution dp of this hit, added to the sums of its species
  //with |dp_i| (the round-off scale of the sums) and the products dp_i dp_j (the statistical covariance of the force).
  //The totals above are not touched, so the existing outputs do not change. Each OpenMP thread has its own element.
  {
    namespace D=Orbiter::Sampling::DragCoefficient;
    double *s=D::SpeciesSums+(thread*PIC::nTotalSpecies+spec)*D::nSpeciesSumFields;

    s[D::SpeciesSumDpX]+=dp[0];
    s[D::SpeciesSumDpY]+=dp[1];
    s[D::SpeciesSumDpZ]+=dp[2];
    s[D::SpeciesSumAbsDpX]+=fabs(dp[0]);
    s[D::SpeciesSumAbsDpY]+=fabs(dp[1]);
    s[D::SpeciesSumAbsDpZ]+=fabs(dp[2]);
    s[D::SpeciesSumDpXX]+=dp[0]*dp[0];
    s[D::SpeciesSumDpYY]+=dp[1]*dp[1];
    s[D::SpeciesSumDpZZ]+=dp[2]*dp[2];
    s[D::SpeciesSumDpXY]+=dp[0]*dp[1];
    s[D::SpeciesSumDpXZ]+=dp[0]*dp[2];
    s[D::SpeciesSumDpYZ]+=dp[1]*dp[2];
    s[D::SpeciesSumDpProjection2]+=dpProjection*dpProjection;   //0 when the upstream speed is 0, as in the total
    s[D::SpeciesSumFlux]+=ParticleWeight/dt;
    D::SpeciesHits[thread*PIC::nTotalSpecies+spec]++;
  }

  //the rate of the kinetic energy gain by the gas
  de=(vInit[0]*vInit[0]+vInit[1]*vInit[1]+vInit[2]*vInit[2] -
      vInitUnchanged[0]*vInitUnchanged[0]-vInitUnchanged[1]*vInitUnchanged[1]-vInitUnchanged[2]*vInitUnchanged[2])*RateFactor/2.0;
  AddToFaceData(TriangleCutFace->UserData.EnergyTransferRate+spec,de/TriangleCutFace->SurfaceArea);

  // Keep the local orientation for each hit. A projection of the final body force along one global normal
  // cannot separate the normal traction from the shear on a triangulated body. ExternalNormal is a unit vector
  // directed into the gas. Reversing its sign leaves the normal-force vector unchanged.
  namespace Drag=Orbiter::Sampling::DragCoefficient;
  const double *normal=TriangleCutFace->ExternalNormal;
  const double normalRate=dp[0]*normal[0]+dp[1]*normal[1]+dp[2]*normal[2];
  double *components=Drag::ComponentSums+(thread*PIC::nTotalSpecies+spec)*Drag::nComponentSumFields;

  for (int axis=0;axis<3;axis++) {
    const double normalForce=normalRate*normal[axis];
    const double tangentialForce=dp[axis]-normalForce;
    components[Drag::NormalSum+axis]+=normalForce;
    components[Drag::TangentialSum+axis]+=tangentialForce;
    components[Drag::AbsNormalSum+axis]+=fabs(normalForce);
    components[Drag::AbsTangentialSum+axis]+=fabs(tangentialForce);
  }

  // Integrate the translational kinetic energy gained by the gas before dividing the per-face
  // result by area for visualization. The stationary wall gains the opposite power from this channel.
  // With adsorption the outgoing translational velocity was set to zero above.
  components[Drag::GasPowerSum]+=de;

  // Observe the same weighted contact used by the production force record,
  // with this face's native identity and no additional call to the wall law.
  if (Orbiter::FacetForces::Enabled) {
    Orbiter::FacetForces::AddHit(*TriangleCutFace,spec,thread,dp,ParticleWeight/dt,de);
  }

  return code;
}


double SurfaceResolution(CutCell::cTriangleFace* t) {
  double res,size;

  size=t->CharacteristicSize();

  if (size<0.01) res=0.01;
  else if (size<1.0) res=0.01*pow(10.0,size);
  else res=0.25;

  //reduce the mesh resolution when run tests
  if (_PIC_NIGHTLY_TEST_MODE_==_PIC_MODE_ON_) { 
    if (_ORBITER__NIGHTLY_TEST_REDUCE_RESOLUTION_MODE_==_PIC_MODE_ON_) {  
      res*=_PIC_NIGHTLY_TEST__GRID_RESOLUTION_MULTIPLIER_;
    }

    //limit the grid resolution with the floor value 
    if (res<_PIC_NIGHTLY_TEST__GRID_RESOLUTION_FLOOR_VALUE_) res=_PIC_NIGHTLY_TEST__GRID_RESOLUTION_FLOOR_VALUE_; 
  }

  return res;
}

double localTimeStep(int spec,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *startNode) {
  double CellSize;

  //Orbiter::CharacteristicSpeed is 50 km/s unless the runtime input sets it
  CellSize=startNode->GetCharacteristicCellSize();
  return 0.3*CellSize/Orbiter::CharacteristicSpeed;
}



double InitLoadMeasure(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node) {
  double res=1.0;

 // for (int idim=0;idim<DIM;idim++) res*=(node->xmax[idim]-node->xmin[idim]);

  return res;
}




/*  double Orbiter::GetTotalProduction(int spec,void *BoundaryElement) {
    return 1.0E20;
  }

  double Orbiter::GetTotalProduction(int spec,int BoundaryElementType,void *BoundaryElement) {
    return GetTotalProduction(spec,BoundaryElement);
  }*/



//the command line: "amps" or, for the drag-coefficient test, "amps -i FILE -case NAME" (OrbiterRuntimeInput.h)
static void PrintUsage(const char *program) {
  printf("usage: %s [-i|--input FILE [-case|--case NAME] [-wall|--surface-model NAME]]\n"
      "  -i FILE    the runtime input (src/INPUT_FILE.md; the drag-coefficient test: input/test/sphere-drag-coefficient.in)\n"
      "  -case NAME the case of FILE; required when FILE has cases\n"
      "  -wall NAME the named wall configuration in a schema 2 file\n"
      "  --list-cases, --list-walls  list names without running\n"
      "  --check-input  validate one resolved input and print its settings\n"
      "  --check-all  validate all schema 2 selections and rank seeds\n",program);
#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
  printf("  -wall-angle DEG  beam incidence from the inward normal (default 45)\n"
         "  -wall-samples N  number of incident particles (default 1000000)\n"
         "  -wall-seed SEED  scattering random-number seed (default 1729)\n");
#endif
}

int main(int argc,char **argv) {
  using InputAction=Orbiter::RuntimeInput::Action;
  std::string RuntimeInputPath,RuntimeCaseName,RuntimeWallName;
  InputAction action=InputAction::Run;
  bool CommandLineError=false,HelpRequested=false;

  //init the particle solver
  PIC::InitMPI();

  //the command line
  for (int i=1;i<argc;i++) {
    std::string option=argv[i];

#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
    if (Orbiter::PlateScatteringTest::ParseOption(option,argc,argv,i,CommandLineError)) continue;
#endif
    std::string *argument=nullptr;
    if (option=="-i" || option=="--input" || option=="-input") argument=&RuntimeInputPath;
    else if (option=="-case" || option=="--case") argument=&RuntimeCaseName;
    else if (option=="-wall" || option=="--wall" || option=="--surface-model") argument=&RuntimeWallName;
    if (argument) {
      if (!argument->empty() || i+1>=argc || argv[i+1][0]=='\0') {
        if (PIC::ThisThread==0) fprintf(stderr,"%s requires exactly one nonempty argument\n",option.c_str());
        CommandLineError=true;
      }
      else *argument=argv[++i];
    }
    else if (option=="--list-cases" || option=="--list-walls" || option=="--check-input" || option=="--check-all") {
      if (action!=InputAction::Run) {
        if (PIC::ThisThread==0) fprintf(stderr,"choose one of --list-cases, --list-walls, --check-input or --check-all\n");
        CommandLineError=true;
      }
      else if (option=="--list-cases") action=InputAction::ListCases;
      else if (option=="--list-walls") action=InputAction::ListWalls;
      else if (option=="--check-input") action=InputAction::CheckInput;
      else action=InputAction::CheckAll;
    }
    else if ((option=="-h")||(option=="--help")) HelpRequested=true;
    else {
      if (PIC::ThisThread==0) fprintf(stderr,"unknown argument '%s'\n",option.c_str());
      CommandLineError=true;
    }
  }

  const bool selectionGiven=!RuntimeCaseName.empty() || !RuntimeWallName.empty();
  if (RuntimeInputPath.empty() && (selectionGiven || action!=InputAction::Run)) {
    if (PIC::ThisThread==0) fprintf(stderr,"input selection, listing and validation require -i FILE\n");
    CommandLineError=true;
  }
  if (selectionGiven && (action==InputAction::ListCases || action==InputAction::ListWalls || action==InputAction::CheckAll)) {
    if (PIC::ThisThread==0) fprintf(stderr,"listing and --check-all take the input file without -case or -wall\n");
    CommandLineError=true;
  }

  if ((CommandLineError==false)&&(HelpRequested==false)) {
    if ((_PIC_NIGHTLY_TEST_MODE_==_PIC_MODE_ON_)&&(_ORBITER_EXECUTE_NEW_TEST_==_PIC_MODE_ON_)) {
      if (RuntimeInputPath.empty()) {
        if (PIC::ThisThread==0) fprintf(stderr,"the drag-coefficient test requires its runtime input: -i FILE -case NAME\n");
        CommandLineError=true;
      }
    }
    else if (RuntimeInputPath.empty()==false) {
      if (PIC::ThisThread==0) fprintf(stderr,"-i: this executable takes no runtime input (only the drag-coefficient test does)\n");
      CommandLineError=true;
    }
  }

  // Keep all ranks on the same path before entering collective startup.
  const int localMode=CommandLineError ? 0 : HelpRequested ? 1 : RuntimeInputPath.empty() ? 2 : 3;
  int minMode,maxMode;
  MPI_Allreduce(&localMode,&minMode,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(&localMode,&maxMode,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (minMode!=maxMode) {
    if (PIC::ThisThread==0) fprintf(stderr,"incompatible Orbiter command lines across MPI ranks\n");
    CommandLineError=true;
  }
  if (CommandLineError||HelpRequested) {
    if (PIC::ThisThread==0) PrintUsage(argv[0]);
    MPI_Finalize();
    return HelpRequested&&(CommandLineError==false) ? EXIT_SUCCESS : EXIT_FAILURE;
  }

  //seed the random number generatore
  if (_COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_) {
    rnd_seed(100);
  }


  PIC::Init_BeforeParser();
  PIC::Alarm::SetAlarm(48*3600-30*60);

  Orbiter::Init_BeforeParser();

  //the runtime input: it is read and checked before the surface and the mesh are read or built
  if (RuntimeInputPath.empty()==false) {
    std::string error,output;

    if (!Orbiter::RuntimeInput::Process(RuntimeInputPath,RuntimeCaseName,RuntimeWallName,action,&output,&error)) {
      if (PIC::ThisThread==0) fprintf(stderr,"invalid runtime input: %s\n",error.c_str());
      MPI_Finalize();
      return EXIT_FAILURE;
    }
    if (action!=InputAction::Run) {
      if (PIC::ThisThread==0) printf("%s",output.c_str());
      MPI_Finalize();
      return EXIT_SUCCESS;
    }

    //run.seed (change 1a, OrbiterRuntimeInput.h): every MPI process restarts its generator with its own seed
    //1+((seed-1+rank) mod INT_MAX) before the surface and the mesh are read or built and before any particle is
    //injected. Without the key nothing is reseeded and the run is the one of the archived nightly references.
    //(The runtime reader refuses the key in the plate-scattering test and in the hybrid mode.)
    if (Orbiter::RuntimeInput::Seed>0) rnd_seed(Orbiter::RuntimeInput::RankSeed(PIC::ThisThread));

    if (PIC::ThisThread==0) {
      printf("$PREFIX: runtime input=%s case=%s\n",RuntimeInputPath.c_str(),RuntimeCaseName.c_str());
      printf("%s",Orbiter::RuntimeInput::Describe().c_str());
      if (!Orbiter::Materials::Enabled()) printf("%s",Surface::RuntimeInput::Describe().c_str());
      fflush(stdout);
    }
  }

#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
  Orbiter::PlateScatteringTest::ConfigureBeam();
#endif

  double xmin[3]={0.0,-1.0,1.0};
  double xmax[3]={1.0,1.0,2.0};



  //load the NASTRAN mesh
  list<CutCell::cSurfaceMeshFile> SurfaceMeshFileList;
  CutCell::cSurfaceMeshFile MeshFile;

  //load the surface model
  for (int iSurfaceModelPart=0;iSurfaceModelPart<Orbiter::SurfaceModel::nTotalSurfaceModelFiles;iSurfaceModelPart++) {
    MeshFile.faceat=Orbiter::SurfaceModel::SurfaceModelSet[iSurfaceModelPart].faceat;
    //MeshFileName is a fixed buffer of the core cut-cell library: write at most its size and stop if the path does not fit
    int length=snprintf(MeshFile.MeshFileName,sizeof(MeshFile.MeshFileName),"%s/%s",PIC::UserModelInputDataPath,Orbiter::SurfaceModel::SurfaceModelSet[iSurfaceModelPart].FileName);
    if ((length<0)||(length>=(int)sizeof(MeshFile.MeshFileName))) exit(__LINE__,__FILE__,"Error: the surface mesh path does not fit CutCell::cSurfaceMeshFile::MeshFileName");

    SurfaceMeshFileList.push_back(MeshFile);
  }

  if (Orbiter::Materials::Enabled()) {
    // A material wall authenticates one BDF. The stock reader preserves
    // each CTRIA3 property ID only when the per-file override is disabled.
    // Refuse an override even if its value is one of the requested IDs.
    if (Orbiter::SurfaceModel::MeshFileFormat!=Orbiter::SurfaceModel::MeshFileFormat_NASTRAN ||
        SurfaceMeshFileList.size()!=1) {
      exit(__LINE__,__FILE__,"Error: Orbiter facet materials require exactly one NASTRAN surface mesh");
    }
    if (SurfaceMeshFileList.front().faceat!=-1) {
      exit(__LINE__,__FILE__,"Error: material attribute_ids require faceat=-1 or no faceat override");
    }
    std::string error;
    if (!Orbiter::Materials::CheckMesh(SurfaceMeshFileList.front().MeshFileName,&error)) {
      exit(__LINE__,__FILE__,error.c_str());
    }
  }

  switch (Orbiter::SurfaceModel::MeshFileFormat) {
  case Orbiter::SurfaceModel::MeshFileFormat_CEA:
    PIC::Mesh::IrregularSurface::ReadCEASurfaceMeshLongFormat(SurfaceMeshFileList,Orbiter::SurfaceModel::ScalingFactor);
    break;

  case Orbiter::SurfaceModel::MeshFileFormat_NASTRAN:
    PIC::Mesh::IrregularSurface::ReadNastranSurfaceMeshLongFormat(SurfaceMeshFileList,Orbiter::SurfaceModel::ScalingFactor);
    break;

  default:
    exit(__LINE__,__FILE__,"Error: the format is unknown");
  }

  if (Orbiter::Materials::Enabled()) {
    // Check the groups that the mover will actually encounter before
    // computing the silhouette, initializing sources or moving particles.
    std::string error;
    if (!Orbiter::Materials::BindAttributes(Orbiter::SurfaceModel::ScalingFactor,&error)) {
      exit(__LINE__,__FILE__,error.c_str());
    }
    if (PIC::ThisThread==0) {
      printf("$PREFIX: bound facet material configuration=%s\n",Orbiter::Materials::ConfigurationJson().c_str());
      fflush(stdout);
    }
  }

  PIC::Mesh::IrregularSurface::GetSurfaceSizeLimits(xmin,xmax);
  PIC::Mesh::IrregularSurface::PrintSurfaceTriangulationMesh("SurfaceTriangulation.dat",PIC::OutputDataFileDirectory);

  //calculate the projection are when the drag coefficient it to be calculated 
  if (Orbiter::Sampling::DragCoefficient::SamplingMode==true) {
    Orbiter::CalculateProjectionArea();
  }


//  PIC::Mesh::IrregularSurface::SmoothRefine(0.5);

  if (PIC::ThisThread==0) {
    PIC::Mesh::IrregularSurface::PrintSurfaceTriangulationMesh(OutputFilePath("SurfaceTriangulation.dat").c_str());
  }


  //set up the s/c object
  //init the nucleus
  cInternalBoundaryConditionsDescriptor OrbiterSurfaceDescriptor;
  cInternalNastranSurfaceData *Orbiter;

//  PIC::BC::InternalBoundary::RotationBody::Init(ReserveSamplingSpace,NULL);
  OrbiterSurfaceDescriptor=PIC::BC::InternalBoundary::NastranSurface::RegisterInternalNastranSurface();
  Orbiter=(cInternalNastranSurfaceData*) OrbiterSurfaceDescriptor.BoundaryElement;

//  Orbiter->PrintTitle=Comet::Sampling::OutputSurfaceDataFile::PrintTitle;
//  Orbiter->PrintVariableList=Comet::Sampling::OutputSurfaceDataFile::PrintVariableList;

//  Nucleus->localResolution=Comet::localSphericalSurfaceResolution;
//  Orbiter->InjectionRate=Orbiter::GetTotalProduction;
  Orbiter->faceat=0;
//  Nucleus->ParticleSphereInteraction=Comet::SurfaceInteraction::ParticleSphereInteraction_SurfaceAccomodation;
//  Orbiter->InjectionBoundaryCondition=Orbiter::SourceProcesses::InjectionBoundaryModel; ///sphereParticleInjection;
//  Nucleus->InjectionBoundaryCondition=Comet::InjectionBoundaryModel_Limited; ///sphereParticleInjection;
  //PIC::BC::UserDefinedParticleInjectionFunction=Comet::InjectionBoundaryModel_Limited;


  for (int idim=0;idim<3;idim++) {
    double OrbiterSize=xmax[idim]-xmin[idim];

    xmin[idim]-=OrbiterSize*Orbiter::DomainSize::xMinOffset[idim];
    xmax[idim]+=OrbiterSize*Orbiter::DomainSize::xMaxOffset[idim];
  }

  PIC::Mesh::mesh->CutCellSurfaceLocalResolution=SurfaceResolution;
  PIC::Mesh::mesh->AllowBlockAllocation=false;
  PIC::Mesh::mesh->init(xmin,xmax,BulletLocalResolution);

  PIC::Mesh::mesh->memoryAllocationReport();
  PIC::Mesh::mesh->GetMeshTreeStatistics();


  //PIC::Mesh::mesh->buildMesh();

  //generate mesh or read from file
  const std::string mesh=std::string(PIC::UserModelInputDataPath)+"/amr.sig="+Orbiter::Mesh::sign+".mesh.bin";
  bool NewMeshGeneratedFlag=false;

  FILE *fmesh=fopen(mesh.c_str(),"r");
  bool useCachedMesh=false;
  if (fmesh!=NULL) {
    useCachedMesh=PIC::Mesh::mesh->HasCurrentMeshCutFaces(fmesh);
    fclose(fmesh);
  }

  if (useCachedMesh) {
    if (PIC::ThisThread==0) printf("$PREFIX: mesh %s is found: loading.... ",mesh.c_str());

    PIC::Mesh::mesh->readMeshFile(mesh.c_str());

    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread==0) printf("done. \n");
  }
  else {
    NewMeshGeneratedFlag=true;
    if (PIC::ThisThread==0) {
      printf("$PREFIX: no current mesh at %s: generating.... ",mesh.c_str());
      fflush(stdout);
    }

    if (PIC::Mesh::mesh->ThisThread==0) {
      PIC::Mesh::mesh->buildMesh();
      PIC::Mesh::mesh->saveMeshFile("mesh.msh");
      MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    }
    else {
      MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
      PIC::Mesh::mesh->readMeshFile("mesh.msh");
    }

    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

    if (PIC::ThisThread==0) {
      printf("  done.\n");
      fflush(stdout);
    }
  }


  PIC::Mesh::mesh->SetParallelLoadMeasure(InitLoadMeasure);
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();



  //initialize the blocks
  PIC::Mesh::initCellSamplingDataBuffer();

  PIC::Mesh::mesh->AllowBlockAllocation=true;
  PIC::Mesh::mesh->AllocateTreeBlocks();

  PIC::Mesh::mesh->memoryAllocationReport();
  PIC::Mesh::mesh->GetMeshTreeStatistics();


  //init the external normals of the cut faces
  double xLightSource[3]={6000.0e3,0,0.0};

  if (PIC::ThisThread==0) {
    PIC::Mesh::IrregularSurface::PrintSurfaceTriangulationMesh(OutputFilePath("SurfaceTriangulation.dat").c_str());
  }

  PIC::Mesh::IrregularSurface::InitExternalNormalVector();
  if (Orbiter::FacetForces::Enabled) Orbiter::FacetForces::Init();

  if (PIC::ThisThread==0) {
    PIC::Mesh::IrregularSurface::PrintSurfaceTriangulationMesh(OutputFilePath("SurfaceTriangulation.dat").c_str());
  }

  //test the shadow procedure
  PIC::Mesh::IrregularSurface::CutFaceAccessCounter::Init();
  PIC::RayTracing::SetCutCellShadowAttribute(xLightSource,true);

  if (PIC::ThisThread==0) {
    PIC::Mesh::IrregularSurface::PrintSurfaceTriangulationMesh(OutputFilePath("SurfaceTriangulation-shadow.dat").c_str());
  }

  //output the volume mesh
  PIC::Mesh::mesh->outputMeshTECPLOT(OutputFilePath("VolumeMesh.dat").c_str());

  //init the volume of the cells'
  PIC::Mesh::mesh->InitCellMeasure();

  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

  //if the new mesh was generated => rename created mesh.msh into amr.sig=0x%lx.mesh.bin
  if (NewMeshGeneratedFlag==true) {
    unsigned long MeshSignature=PIC::Mesh::mesh->getMeshSignature();

    if (PIC::Mesh::mesh->ThisThread==0) {
      char command[300];

      printf("$PREFIX: Renaming the mesh file to amr.sig=0x%lx.mesh.bin.....  ",MeshSignature);
      sprintf(command,"mv mesh.msh amr.sig=0x%lx.mesh.bin",MeshSignature);
      //a failed rename only means that the next run generates the mesh again
      if (system(command)==0) printf(" done.\n");
      else printf(" failed (\"%s\"): the new mesh is not cached.\n",command);
    }
  }

  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);



//  PIC::ParticleWeightTimeStep::maxReferenceInjectedParticleNumber=2000; //0; //00; //*10;
//  PIC::RequiredSampleLength=500; //00; //0; //0;


  PIC::Init_AfterParser ();
  PIC::Mover::Init();

#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
  Orbiter::PlateScatteringTest::Run(SurfaceBoundaryCondition);
  MPI_Finalize();
  return EXIT_SUCCESS;
#endif

  //set up the time step
  PIC::ParticleWeightTimeStep::LocalTimeStep=localTimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();



  //create the list of mesh nodes where the injection boundary conditinos are applied
  PIC::BC::BlockInjectionBCindicatior=Orbiter::UpstreamBC::BoundingBoxParticleInjectionIndicator;
  PIC::BC::userDefinedBoundingBlockInjectionFunction=Orbiter::UpstreamBC::BoundingBoxInjection;
  PIC::BC::InitBoundingBoxInjectionBlockList();


  PIC::ParticleWeightTimeStep::LocalBlockInjectionRate=Orbiter::UpstreamBC::BoundingBoxInjectionRate;
  for (int s=0;s<PIC::nTotalSpecies;s++) PIC::ParticleWeightTimeStep::initParticleWeight_ConstantWeight(s);

  for (int s=0;s<PIC::nTotalSpecies;s++) PIC::ParticleWeightTimeStep::AdjustParticleWeight_ConstantWeightOverTimeStep_KeepMinParticleWeight(s);

  //init the particle buffer
//  PIC::ParticleBuffer::Init(1000000);

  //set the model of the boundary conditinos
  PIC::Mover::ProcessTriangleCutFaceIntersection=SurfaceBoundaryCondition;


  //determine the total number of the iterations to perform
  //in the test-mode run 100 iterations and than output the particle data statistics
  int nIterations,nTotalIterations=100000001;

  if (_PIC_NIGHTLY_TEST_MODE_ == _PIC_MODE_ON_) {

    if (_ORBITER_EXECUTE_NEW_TEST_==_PIC_MODE_ON_) {
      DragCoefficientTest::Execute();
    }

    nTotalIterations=_PIC_NIGHTLY_TEST__TOTAL_ITERATION_NUMBER_;   
  } 

  //time step
  for (long int niter=0;niter<nTotalIterations;niter++) {
    static int LastDataOutputFileNumber=-1;

    PIC::TimeStep();

    if ((PIC::DataOutputFileNumber!=0)&&(PIC::DataOutputFileNumber!=LastDataOutputFileNumber)) {
      PIC::RequiredSampleLength*=2;
      if (PIC::RequiredSampleLength>1000) PIC::RequiredSampleLength=1000;


      LastDataOutputFileNumber=PIC::DataOutputFileNumber;
      if (PIC::Mesh::mesh->ThisThread==0) cout << "The new sample length is " << PIC::RequiredSampleLength << endl;
    }

    if (PIC::Mesh::mesh->ThisThread==0) {
      time_t TimeValue=time(NULL);
      tm *ct=localtime(&TimeValue);

      printf(": (%i/%i %i:%i:%i), Iteration: %ld  (current sample length:%ld, %ld interations to the next output)\n",ct->tm_mon+1,ct->tm_mday,ct->tm_hour,ct->tm_min,ct->tm_sec,niter,PIC::RequiredSampleLength,PIC::RequiredSampleLength-PIC::CollectingSampleCounter);
    }
  }

  //output the particle statistics for the nightly tests
  if (_PIC_NIGHTLY_TEST_MODE_ == _PIC_MODE_ON_) {
    PIC::RunTimeSystemState::GetMeanParticleMicroscopicParameters(OutputFilePath("test_Orbiter.dat").c_str());
  }

  MPI_Finalize();
  cout << "End of the run:" << PIC::nTotalSpecies << endl;

  return EXIT_SUCCESS;
}
