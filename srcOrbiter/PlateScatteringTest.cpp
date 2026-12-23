#include "pic.h"
#include "PlateScatteringTest.h"

#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_

#include "../models/surface/Surface.h"
#include "OrbiterRuntimeInput.h"
#include "ForceRecord.h"
#include <array>
#include <cerrno>
#include <climits>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <vector>

namespace Orbiter::PlateScatteringTest {
namespace {
using Vector=std::array<double,3>;
using Node=cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
namespace Counters=PIC::Mover::ForceFreeCutSurfaceDiagnostics;
namespace Drag=Orbiter::Sampling::DragCoefficient;

// Right-handed plate frame of the front face in the CEA plate.mail fixture.
constexpr Vector normal={0.8,0.48,0.36},tangent={-0.6,0.64,0.48},binormal={0.0,-0.6,0.8};
constexpr double apertureWidth=1.0; // central beam aperture on the plate [m]
constexpr double duration=1.0; // represented beam exposure [s]
constexpr double launchHeight=0.005; // normal distance to the target face [m]
double overrideAngle=-1.0,angle;
int overrideSamples=0,overrideSeed=0,samples,seed;
Vector beam;
double beamSpeed,weight;
WallCallback wall=nullptr;
Vector outgoing;
int hits,wallResult;
double maxHitError=0.0;

double Dot(const Vector& a,const Vector& b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

Vector InWallFrame(const Vector& v) {
  return {Dot(v,normal),Dot(v,tangent),Dot(v,binormal)};
}

void Require(bool condition,const char *message) {
  if (!condition) exit(__LINE__,__FILE__,message);
}

int ObserveWall(long int ptr,double *x,double *v,CutCell::cTriangleFace *face,Node *node) {
  Require(++hits==1,"plate scattering: repeated wall impact in a single trial");
  const Vector faceNormal={face->ExternalNormal[0],face->ExternalNormal[1],face->ExternalNormal[2]};
  Require(Dot(faceNormal,normal)>1.0-1.0e-12,"plate scattering: hit a face outside the front plate");
  maxHitError=std::max(maxHitError,std::fabs(Dot({x[0],x[1],x[2]},normal)));
  Require(maxHitError<1.0e-10,"plate scattering: hit is off the front plane");
  for (int axis=0;axis<3;axis++) Require(std::fabs(v[axis]-beam[axis])<1.0e-10,
      "plate scattering: unexpected incident velocity");

  // The wall converts one simulated impact to its contribution per exposure.
  node->block->SetLocalParticleWeight(weight,0);
  node->block->SetLocalTimeStep(duration,0);
  wallResult=wall(ptr,x,v,face,node);
  outgoing=InWallFrame({v[0],v[1],v[2]});
  return wallResult;
}

void RemoveReflected(long int ptr,Node *startNode) {
  Vector x,v;
  PIC::ParticleBuffer::GetX(x.data(),ptr);
  PIC::ParticleBuffer::GetV(v.data(),ptr);
  Require(Dot(x,normal)>0.0 && Dot(v,normal)>0.0,
      "plate scattering: reflected tracer did not finish on the gas side");
  const Vector moved=InWallFrame(v);
  Require(moved==outgoing,"plate scattering: the recorded and propagated velocities differ");
  Node *node=PIC::Mesh::mesh->findTreeNode(x.data(),startNode);
  int i,j,k;
  Require(node!=nullptr && node->block!=nullptr && PIC::Mesh::mesh->FindCellIndex(x.data(),i,j,k,node,false)>=0,
      "plate scattering: reflected tracer has no cell");
  const int cell=i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k);
  Require(node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k))->Measure>0.0,
      "plate scattering: reflected tracer finished in a cell with no gas volume");
#if _PIC_MOVER__MPI_MULTITHREAD_ == _PIC_MODE_ON_
  Require(atomic_exchange(node->block->tempParticleMovingListTable+cell,-1)==ptr,
      "plate scattering: unexpected temporary particle list");
  PIC::ParticleBuffer::DeleteParticle(ptr);
#elif _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
  auto &head=node->block->tempParticleMovingListTable[cell];
  Require(head==ptr,"plate scattering: unexpected temporary particle list");
  PIC::ParticleBuffer::DeleteParticle(ptr,head);
#else
  auto *list=node->block->GetTempParticleMovingListMultiThreadTable(0,i,j,k);
  Require(list->first==ptr && list->last==ptr,"plate scattering: unexpected temporary particle list");
  PIC::ParticleBuffer::DeleteParticle(ptr,list->first);
  list->last=-1;
#endif
}

void WriteVector(std::ostream& out,const Vector& v) {
  out << '[' << v[0] << ',' << v[1] << ',' << v[2] << ']';
}
}

bool ParseOption(const std::string& option,int argc,char **argv,int& index,bool& error) {
  if (option!="-wall-angle" && option!="-wall-samples" && option!="-wall-seed") return false;

  if (++index<argc) {
    char *end=nullptr;
    errno=0;
    if (option=="-wall-angle") {
      const double value=std::strtod(argv[index],&end);
      if (errno==0 && end!=argv[index] && *end=='\0' && value>=0.0 && value<90.0) {
        overrideAngle=value;
        return true;
      }
    }
    else {
      const long value=std::strtol(argv[index],&end,10);
      if (errno==0 && end!=argv[index] && *end=='\0' && value>0 && value<=INT_MAX) {
        if (option=="-wall-samples") overrideSamples=value;
        else overrideSeed=value;
        return true;
      }
    }
  }
  if (PIC::ThisThread==0) std::fprintf(stderr,"invalid value for %s\n",option.c_str());
  error=true;
  return true;
}

void SetRunParameters(double angleDegrees,int sampleCount,int randomSeed) {
  angle=overrideAngle>=0.0 ? overrideAngle : angleDegrees;
  samples=overrideSamples>0 ? overrideSamples : sampleCount;
  seed=overrideSeed>0 ? overrideSeed : randomSeed;
}

// Use the identical rotation for preflight and injection. In particular,
// -wall-angle may override the angle in a named laboratory case.
Surface::Beam::Incident ResolveBeam(const double *velocity,double angleDegrees) {
  const Vector upstream={velocity[0],velocity[1],velocity[2]};
  const double speed=std::sqrt(Dot(upstream,upstream));
  const double theta=Pi*(overrideAngle>=0 ? overrideAngle : angleDegrees)/180.0;
  Vector v;
  for (int d=0;d<3;d++) v[d]=speed*(-std::cos(theta)*normal[d]+std::sin(theta)*tangent[d]);
  return {v,normal};
}

void ConfigureBeam() {
  Require(RuntimeInput::Loaded && PIC::nTotalSpecies==1 && PIC::nTotalThreadsOpenMP==1,
      "plate scattering requires runtime input, one species, and one thread per MPI rank");
  const Vector upstream={UpstreamBC::Velocity[0],UpstreamBC::Velocity[1],UpstreamBC::Velocity[2]};
  beamSpeed=std::sqrt(Dot(upstream,upstream));
  Require(beamSpeed>0.0 && UpstreamBC::NumberDensity[0]>0.0,"plate scattering requires a finite beam speed and density");
  beam=ResolveBeam(upstream.data(),angle).velocity;
  for (int d=0;d<3;d++) {
    UpstreamBC::Velocity[d]=beam[d];
  }
}

void Run(WallCallback productionWall) {
  Require(Drag::SamplingMode,"plate scattering requires production force sampling");
  wall=productionWall;
  PIC::Mover::ProcessTriangleCutFaceIntersection=ObserveWall;
  Counters::Reset();
  const int rank=PIC::ThisThread,ranks=PIC::nTotalThreads;
  // An explicit rnd_seed initializes identical Mersenne streams on every rank
  // unless the caller supplies a distinct seed. Preserve the serial seed on rank 0.
  const int rankSeed=1+(static_cast<long long>(seed)-1+rank)%INT_MAX;
  rnd_seed(rankSeed);

  const double area=apertureWidth*apertureWidth;
  const double flux=UpstreamBC::NumberDensity[0]*-Dot(beam,normal);
  weight=flux*area*duration/samples;
  const double timeToWall=launchHeight/-Dot(beam,normal);
  const bool adsorption=Surface::Model::Selected[0]==Surface::Model::Adsorption;
  const double missing=std::numeric_limits<double>::quiet_NaN();
  std::vector<Vector> events;
  events.reserve(static_cast<size_t>(samples)/ranks+1);

  // Cover the homogeneous interior aperture with a grid independent of the wall RNG.
  const int columns=static_cast<int>(std::ceil(std::sqrt(samples)));
  const int rows=1+(samples-1)/columns;
  for (int trial=0;trial<samples;trial++) {
    const double s=apertureWidth*((trial%columns+0.25)/columns-0.5);
    const double t=apertureWidth*((trial/columns+0.75)/rows-0.5);
    Vector x;
    for (int d=0;d<3;d++) x[d]=s*tangent[d]+t*binormal[d]-timeToWall*beam[d];
    Node *startNode=PIC::Mesh::mesh->findTreeNode(x.data());
    Require(startNode!=nullptr,"plate scattering: launch outside the gas mesh");
    if (startNode->Thread!=rank) continue;  // the AMR owner launches each global aperture point once
    Require(startNode->block!=nullptr,"plate scattering: unallocated owned launch block");
    const long int ptr=PIC::ParticleBuffer::GetNewParticle();
    PIC::ParticleBuffer::SetX(x.data(),ptr);
    PIC::ParticleBuffer::SetV(beam.data(),ptr);
    PIC::ParticleBuffer::SetI(0,ptr);
    PIC::ParticleBuffer::SetIndividualStatWeightCorrection(1.0,ptr);

    hits=0;
    const int outcome=PIC::Mover::ForceFreeCutSurface(ptr,1.01*timeToWall,startNode);
    Require(hits==1,"plate scattering: incident particle missed the plate");
    if (adsorption) {
      Require(wallResult==_PARTICLE_DELETED_ON_THE_FACE_ && outcome==_PARTICLE_LEFT_THE_DOMAIN_,
          "plate scattering: an adsorbed particle remains in the domain");
      events.push_back({missing,missing,missing});
    }
    else {
      Require(wallResult==_PARTICLE_REJECTED_ON_THE_FACE_ && outcome==_PARTICLE_MOTION_FINISHED_,
          "plate scattering: a reflected particle did not finish its flight");
      RemoveReflected(ptr,startNode);
      events.push_back(outgoing);
    }
  }

  const auto& counts=Counters::Counters;
  const int localSamples=static_cast<int>(events.size());
  Require(Drag::ModelParticleCounter[0]==localSamples && counts.Interactions==static_cast<unsigned long long>(localSamples) &&
      counts.Absorbed==static_cast<unsigned long long>(adsorption ? localSamples : 0) &&
      counts.Errors()==0 && counts.DomainBoundary==0 && PIC::ParticleBuffer::GetAllPartNum()==0,
      "plate scattering: particle and surface-event counts did not close");

  static_assert(sizeof(Vector)==3*sizeof(double));
  std::vector<int> rankSamples(ranks),offsets(ranks);
  MPI_Allgather(&localSamples,1,MPI_INT,rankSamples.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
  long long total=0;
  for (int r=0;r<ranks;r++) {
    offsets[r]=static_cast<int>(total);
    total+=rankSamples[r];
    Require(total<=samples,"plate scattering: duplicate global impacts");
  }
  Require(total==samples,"plate scattering: global impact count does not close");

  // Collect each velocity triple as one MPI element. The binary file follows
  // rank order, with trials in aperture order within each rank.
  MPI_Datatype velocityType;
  MPI_Type_contiguous(3,MPI_DOUBLE,&velocityType);
  MPI_Type_commit(&velocityType);
  std::vector<Vector> allEvents(rank==0 ? samples : 0);
  MPI_Gatherv(events.data(),localSamples,velocityType,allEvents.data(),rankSamples.data(),
      offsets.data(),velocityType,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Type_free(&velocityType);

  const double localRates[]={Drag::dpX[0],Drag::dpY[0],Drag::dpZ[0],Drag::Flux[0]};
  double rates[4],planeError;
  double componentRates[Drag::nComponentSumFields]={};
  unsigned long long absorbed;
  MPI_Reduce(localRates,rates,4,MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  // Every simulated beam impact already carries its share of the full exposure. The production wall
  // accumulates normal and tangential impulse rates and power during each hit. This test drives that
  // callback without a time-stepping loop, so the whole beam experiment is one sampling iteration.
  MPI_Reduce(Drag::ComponentSums,componentRates,Drag::nComponentSumFields,MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Reduce(&counts.Absorbed,&absorbed,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Reduce(&maxHitError,&planeError,1,MPI_DOUBLE,MPI_MAX,0,MPI_GLOBAL_COMMUNICATOR);
  if (rank!=0) return;
  std::ofstream raw("wall-events.f64",std::ios::binary);
  raw.write(reinterpret_cast<const char*>(allEvents.data()),allEvents.size()*sizeof(Vector));
  raw.close();
  Require(!raw.fail(),"plate scattering: failed to write outgoing velocities");

  // The force is the production wall accumulator divided by the aperture area.
  const Vector stress=InWallFrame({rates[0]/area,rates[1]/area,rates[2]/area});
  std::ofstream out("wall-summary.json");
  const int model=Surface::Model::Selected[0];
  const bool experimental=model==Surface::Model::Raw3DBeam || model==Surface::Model::DCLLBeam;
  // Report the exact SI k_B used by the laboratory laws. Existing models
  // continue to use the AMPS constant and retain the old output contract.
  const double kb=experimental ? Surface::Raw3D::Boltzmann : Kbol;
  if (experimental) {
    std::ofstream receipt("wall-parameters.txt");
    receipt<<Surface::RuntimeInput::Describe()<<Surface::RuntimeInput::ParameterLines();
    receipt.close();
    Require(!receipt.fail(),"plate scattering: failed to save experimental settings");
  }
  out << std::setprecision(17) << "{\n  \"angle_deg\": " << angle << ",\n  \"samples\": " << samples
      << ",\n  \"seed\": " << seed << ",\n  \"absorbed\": " << absorbed
      << ",\n  \"mass_kg\": " << PIC::MolecularData::GetMass(0) << ",\n  \"boltzmann_j_k\": " << kb
      << ",\n  \"wall_temperature_k\": " << Surface::Temperature::Isothremal::Temp
      << ",\n  \"impact_flux_m-2_s-1\": " << flux << ",\n  \"measured_impact_flux_m-2_s-1\": " << rates[3]/area
      << ",\n  \"aperture_m2\": " << area << ",\n  \"max_hit_plane_error_m\": " << planeError
      << ",\n  \"incoming_m_s\": ";
  WriteVector(out,InWallFrame(beam));
  out << ",\n  \"mpi_ranks\": " << ranks << ",\n  \"samples_by_rank\": [";
  for (int r=0;r<ranks;r++) out << (r ? "," : "") << rankSamples[r];
  out << "],\n  \"wall_stress_pa\": ";
  WriteVector(out,stress);
  out << "\n}\n";
  out.close();
  Require(!out.fail(),"plate scattering: failed to write run summary");
  // Use the flight writer and keep the existing wall-summary.json contract. The verifier can compare the
  // component record to the recorded beam velocities and the analytical traction of a single flat wall.
  Drag::ForceRecord::WriteComponents(0,1,componentRates);
  std::printf("PASS plate scattering: %d impacts, %llu absorbed, angle %.6g deg\n",
      samples,absorbed,angle);
}
}

#endif
