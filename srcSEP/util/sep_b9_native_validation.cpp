#include "sep_b9_native_validation.h"
#include "sep_b6_native_validation.h"
#include "../legacy_b9_exchange.h"
#include "../physics_checkpoint.h"
#include "../test/b9/legacy_exchange_oracle.h"
#include "../turbulence_production_adapter.h"
#include "sep_run_configuration.h"
#include "sep_background_runtime.h"
#include "sep_source_lifecycle.h"
#include "sep_transactional_output.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>
#ifdef _OPENMP
#include <omp.h>
#endif

void amps_time_step();

namespace SEP { namespace Testing {
namespace {

namespace A=Transport::PICAdapter;
namespace C=Transport::Coefficient;
namespace D=Turbulence::PICAdapter;
namespace E=Turbulence::LegacyExchange;
namespace R=Turbulence::LegacyRates;
namespace FL=PIC::FieldLine;
namespace PB=PIC::ParticleBuffer;
namespace W=AlfvenTurbulence_Kolmogorov;
namespace SW=W::WaveNumberResolved;
namespace CP=PhysicsCheckpoint;

bool All(bool condition) {
  int flag=condition;
  MPI_Allreduce(MPI_IN_PLACE,&flag,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  return flag!=0;
}

long NoInjection() {return 0;}

struct Scope {
  decltype(PIC::BC::UserDefinedParticleInjectionFunction) injection=PIC::BC::UserDefinedParticleInjectionFunction;
  ~Scope() {D::SelectB9Diagnostic(nullptr); PIC::BC::UserDefinedParticleInjectionFunction=injection;}
};

double* Waves(FL::cFieldLineSegment* cell,bool spectral) {
  return cell->GetDatum_ptr(spectral ? SW::SpectralWaveEnergy : W::CellIntegratedWaveEnergy);
}

long double Kinetic(long pointer,double mass) {
  // Independent readback via the velocity squared and rationalized gamma-1.
  // The diagnostic intentionally does not use the transaction's orbit decode.
  const long double c=SpeedOfLight;
  const long double v=PB::GetVParallel(pointer),n=PB::GetVNormal(pointer);
  const long double beta2=(v*v+n*n)/(c*c);
  const long double invGamma=std::sqrt(1-beta2);
  return mass*c*c*beta2/(invGamma*(1+invGamma));
}

// Read continuation variables directly from the live particle and wave
// owners. A text stream with max_digits10 distinguishes adjacent values
// and does not share the checkpoint's encoder or traversal order.
bool Observe(const std::string& directory,const std::string& name,
             const D::B9Diagnostic& diagnostic,bool spectral) {
  std::ofstream out(directory+"/b10-"+name+"-"+std::to_string(PIC::ThisThread)+".txt");
  out<<std::setprecision(std::numeric_limits<long double>::max_digits10);
  out<<"clock "<<Background::SimulationTimeSeconds()<<" step "<<diagnostic.completed<<'\n';
  // Record the native datum offsets for the CRC-valid file perturbations.
  // The runner couples these offsets to this writer/build instead of
  // assuming that native segment layouts are portable across builds.
  out<<"layout "<<W::CellIntegratedWaveEnergy.offset<<' '<<W::WaveEnergyDensity.offset<<' '
     <<(spectral?SW::SpectralWaveEnergy.offset:-1)<<' '<<(spectral?R::SpectralBins:0)<<'\n';
  auto& line=FL::FieldLinesAll[0];
  const int width=spectral ? 2*R::SpectralBins : 2;
  // Read ownership from the live segments so an incorrect decomposition
  // fails against the fixed two-owner fixture even if all restart arms agree.
  out<<"owners";
  for(int i=0;i<line.GetTotalSegmentNumber();++i)out<<' '<<line.GetSegment(i)->Thread;
  out<<'\n';
  std::map<std::uint64_t,long> ids;
  for(int i=0;i<line.GetTotalSegmentNumber();++i) {
    auto* cell=line.GetSegment(i);
    out<<"wave "<<i;
    for(int j=0;j<width;++j)out<<' '<<Waves(cell,spectral)[j];
    const auto* totals=Waves(cell,false);
    for(int j=0;j<2;++j)out<<' '<<totals[j];
    const auto* density=cell->GetDatum_ptr(W::WaveEnergyDensity);
    for(int j=0;j<3;++j)out<<' '<<density[j];
    out<<'\n';
    for(long p=cell->FirstParticleIndex;p!=-1;p=PB::GetNext(p)) {
      std::uint64_t id=0;
      if(!A::ReadParticleIdentity(PB::GetParticleDataPointer(p),&id).ok()||
          !ids.emplace(id,p).second)return false;
    }
  }
  for(const auto& orbit:diagnostic.particles) {
    const auto it=ids.find(orbit.id);
    if(it==ids.end())continue;
    const auto ptr=it->second;
    Transport::OperatorRandomState states[3];
    std::memcpy(states,PB::GetParticleDataPointer(ptr)+Offset::OperatorRandomStates,sizeof states);
    double x[3];PB::GetX(x,ptr);
    out<<"particle "<<orbit.id<<' '<<orbit.segment<<' '<<PB::GetFieldLineCoord(ptr)<<' '
       <<x[0]<<' '<<x[1]<<' '<<x[2]<<' '<<PB::GetVParallel(ptr)<<' '<<PB::GetVNormal(ptr)
       <<' '<<PB::GetIndividualStatWeightCorrection(ptr)<<' '<<orbit.mesh.momentum<<' '
       <<orbit.pitchState<<' '<<orbit.opticalDepth<<' '<<orbit.requestConsumed;
    for(const auto& state:states)out<<' '<<state.stream.keyIdentity<<' '<<state.stream.integerState
        <<' '<<state.acceptedIntervals<<' '<<state.stream.hasSpareNormal<<' '<<state.stream.spareNormal;
    out<<'\n';
    ids.erase(it);
  }
  const auto& receipt=diagnostic.last;
  out<<"receipt "<<receipt.particles<<' '<<receipt.events<<' '<<receipt.particleJ<<' '
     <<receipt.magneticJ<<' '<<receipt.externalHoldingJ<<' '<<receipt.toleranceJ<<' '
     <<receipt.firstParticleRatePerS<<'\n';
  if(name=="final") {
    for(const auto& event:diagnostic.observedEvents)
      out<<"event "<<event.particleId<<' '<<event.link.elapsedS<<' '<<event.link.from<<' '
         <<event.link.to<<' '<<event.link.bin<<'\n';
    auto workers=diagnostic.observedWorkers;
    std::sort(workers.begin(),workers.end());
    out<<"workers";
    for(int worker:workers)out<<' '<<worker;
    out<<'\n';
  }
#if _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_ && _CUDA_MODE_ == _OFF_
  out<<"rng "<<RandomNumberGenerator::rndLastSeed<<' '<<RandomNumberGenerator::gen<<' '
     <<RandomNumberGenerator::dist<<' '<<RandomNumberGenerator::NormalSpareAvailable<<' '
     <<RandomNumberGenerator::NormalSpare<<'\n';
#endif
  out.close();
  return ids.empty()&&out.good();
}

Result RunNative(bool checkpoint) {
  Result result;
  const auto context=GetExecutionContext();
  if (context.inputPath.empty()) {
    result.status=Status::Skip;
    result.message="B9N01 requires an explicit B9 native fixture";
    return result;
  }
  std::ifstream in(context.inputPath);
  std::string schema,mode,extra;
  std::string role,path,recovery;
  int branch=0,orientation=0;
  const bool header=bool(in>>schema>>mode>>branch>>orientation)&&
      (!checkpoint||bool(in>>role>>std::quoted(path)));
  if(checkpoint&&header)in>>std::quoted(recovery);
  const bool write=role=="write",resume=role=="resume";
  const std::map<std::string,std::string> refusalMarkers{
      {"rank-refusal","original MPI rank count"},
      {"crc-refusal","incompatible, corrupt, missing"},
      {"late-refusal","B10 late owner veto"},
      {"duplicate-refusal","duplicate or unordered B10 orbit"},
      {"pitch-refusal","B10 pitch index is outside"},
      {"depth-refusal","B10 residual optical depth is negative"},
      {"missing-refusal","missing B10 orbit history for a live particle"},
      {"submode-refusal","stationary legacy submode differs"},
      {"save-refusal","B10 cut is not the last committed exchange interval"},
      {"flux-refusal","B10 checkpoint disagrees with stationary magnetic flux"},
      {"open-window-refusal","not an active source birth window"},
      {"pending-queue-refusal","requires empty B9 proposal queues"},
      {"moving-list-refusal","requires completed native moving lists"},
      {"failed-batch-refusal","requires a committed B9 generation"},
      {"replica-refusal","sections disagree on replicated state"},
      {"orphan-refusal","orphan B10 orbit is absent from the immutable catalog"},
      {"branch-refusal","exchange frame or signed receipt is incompatible"},
      {"grid-refusal","B10 orbit grid differs from the certified mesh or link map"},
      {"derived-refusal","inconsistent derived legacy wave density"},
      {"topology-refusal","vertex position differs"},
      {"purpose-refusal","checkpoint run purpose differs"},
      {"abi-refusal","incompatible, corrupt, missing"},
      {"numeric-format-refusal","incompatible B10 checkpoint numeric format"},
      {"thread-refusal","CPU MPI-only"}};
  const bool refusal=refusalMarkers.count(role)!=0;
  const bool hybrid=role=="openmp"||role=="thread-refusal";
  const bool twoOwners=checkpoint&&mode=="both-owners";
  const bool workerCells=checkpoint&&mode=="worker-cells"&&hybrid;
  const bool feedback=mode=="feedback-growth" || mode=="feedback-damping" ||
      mode=="feedback-growth-frozen" || mode=="feedback-damping-frozen";
  const bool gap=mode=="gap", edge=mode=="edge";
  const bool spectral=SW::IsActive();
  double hostDt=0;
  double sepDensity=250;
  int replicasPerNode=0;
  std::uint64_t seedId=0;
  const bool feedbackInputs=!feedback || (bool(in>>hostDt>>replicasPerNode>>seedId) &&
      (schema=="srcsep-b9-native-v1" || bool(in>>sepDensity)) &&
      (hostDt==100 || hostDt==50 || hostDt==25) && replicasPerNode>0 &&
      replicasPerNode<=32 && seedId!=0 && (sepDensity==250 || sepDensity==600));
  if (!All(header && feedbackInputs && !(in>>extra) &&
      (checkpoint ? schema=="srcsep-b10-native-v1" && !feedback &&
          (role=="continuous"||write||resume||refusal||hybrid) :
          schema=="srcsep-b9-native-v1" || (feedback && schema=="srcsep-b9-native-v2")) &&
      (branch==1 || branch==-1) &&
      (orientation==1 || orientation==-1) &&
      (mode=="growth" || mode=="damping" || mode=="coupled" || mode=="frozen" || mode=="off" ||
       (!checkpoint&&(mode=="peer-refusal" || mode=="two-branches")) ||
       gap || (edge && spectral) || feedback || twoOwners || workerCells) &&
      FL::nFieldLine==1 && PIC::nTotalSpecies==1 && PB::GetAllPartNum()==0 &&
      A::PendingWaveContributionsEmpty())) {
    result.message="B9 requires an empty controlled analytic proton executable and a valid request";
    return result;
  }
  auto& line=FL::FieldLinesAll[0];
  constexpr int cells=16;
  constexpr int target=10;
  constexpr double fieldT=5e-9, numberDensity=4.792267349250855e6, volume=1e15;
  const double lengthM=feedback ? 2e10 : 1e9;
  if (!All(line.GetTotalSegmentNumber()>=cells && !line.ExternallyManagedGeometry)) {
    result.message="B9 fixture does not have an unclaimed native line";
    return result;
  }
  const bool peer=mode=="peer-refusal", duplex=mode=="two-branches";
  const bool prescribed=mode=="growth" || mode=="damping" || peer || duplex;
  constexpr int other=3;
  const std::array<int,8> workerSegments{{target,2,3,4,5,9,11,12}};
  const auto seededCell=[&](int cell) {
    return cell==target || ((peer||twoOwners)&&cell==other) ||
        (workerCells&&std::find(workerSegments.begin(),workerSegments.end(),cell)!=workerSegments.end());
  };
  const double dt=feedback ? hostDt : prescribed ? 0.5 : 100;
  const int active=branch>0 ? 0 : 1, stride=spectral ? R::SpectralBins : 1;
  const double mass=PIC::MolecularData::GetMass(0);
  R::Background background;
  background.magneticFieldT=fieldT;
  background.massDensityKgPerM3=numberDensity*mass;
  background.protonMassKg=mass;
  background.protonChargeC=PIC::MolecularData::GetElectricCharge(0);
  background.permeability=VacuumPermeability;
  background.lightSpeedMPerS=SpeedOfLight;
  D::B9Diagnostic diagnostic;
  diagnostic.restartEnabled=checkpoint;
  diagnostic.mode=prescribed ? D::B9Mode::PrescribedTransfer : mode=="off" ? D::B9Mode::ExchangeOff :
      mode.find("frozen")!=std::string::npos ? D::B9Mode::FrozenWaves : D::B9Mode::Coupled;
  if (!All(E::PrepareFrame(background,branch,orientation,&diagnostic.frame).ok())) return result;

  // Fixed uniform interior geometry gives the native mover the same
  // plasma frame and magnetic density as the independent SI fixture.
  line.CutBack(line.GetTotalSegmentNumber()-cells);
  Background::SnapshotStore::Instance().ResetForTests();
  double field[3]={orientation*fieldT,0,0}, zero[3]={};
  for (int i=0;i<=cells;++i) {
    double x[3]={0.8*_AU_+i*1e9+(i>target ? lengthM-1e9 : 0),0,0};
    auto* vertex=line.GetVertex(i);
    vertex->SetX(x);
    vertex->SetMagneticField(field);
    vertex->SetPlasmaDensity(numberDensity);
    vertex->SetPlasmaVelocity(zero);
  }
  line.UpdateLength();
  PIC::ParallelFieldLines::StaticDecompositionSegmentNumber(line.GetFirstSegment());
  PIC::ParallelFieldLines::GenerateThreadSegmentTable();
  auto configuration=Run::Active().get();
  configuration.populationControl.minimumParticlesPerCell=0;
  configuration.populationControl.maximumParticlesPerCell=100000;
  configuration.mergeMinimum.value=0;
  configuration.mergeMaximum.value=100000;
  auto& wave=configuration.turbulence;
  wave.advectionEnabled=wave.reflectionEnabled=wave.cascadeEnabled=wave.shockInjectionEnabled=false;
  wave.coupling=Turbulence::CouplingPolicy::Disabled;
  auto& coefficient=configuration.coefficients;
  coefficient.source=C::SourceMode::SelfConsistent;
  coefficient.pitchAngle=C::PitchAngleKind::Constant;
  coefficient.constantDmumuPerS=0;
  coefficient.meanFreePath=C::MeanFreePathKind::FromSpatial;
  coefficient.amplitudePolicy=C::TurbulenceAmplitudePolicy::Reject;

  if (!All(Run::InstallActive(configuration).ok() && C::SetActiveConfiguration(coefficient).ok() &&
           Turbulence::SetActiveConfiguration(wave).ok())) return result;
  Mover::SelectProductionMover(Mover::ProductionMover::FocusedTransportDiffusion);
  AccountAdiabaticCoolingFlag=false;
  // Freeze the pilot seed before the native source layout binds campaign
  // identity. The two paired arms then initialize identical keyed streams.
  if (feedback) A::CampaignRandomSeed=seedId;
  const double epoch=Background::SimulationTimeSeconds();
  FieldLine::FluxTubeGeometry::SetMagneticFluxWb(0,fieldT*volume/lengthM,
      "B9 stationary interior proton oracle",epoch);
  if (!All(line.RegisterGeometryOwner(checkpoint?"b10-stationary-exchange":"b9-stationary-exchange",epoch).ok())) return result;
  if (!All(SourceLifecycle::InitializeFreshDiagnosticLayout().ok())) return result;
  if(checkpoint)PIC::SamplingMode=_DISABLED_SAMPLING_MODE_;

  const int bin=34;  // B6 physical same-bin reference, not the historical bin 15.
  const double seed=prescribed ? 1e-5 : 1.0;
  const long double request=mode=="damping" ? -3e-7L : prescribed ? 3e-7L : 0;
  std::array<double,R::SpectralBins> original{};
  for (int i=0;i<cells && !resume;++i) {
    auto* cell=line.GetSegment(i);
    auto* totals=Waves(cell,false);
    totals[0]=totals[1]=0;
    if (spectral) std::fill_n(Waves(cell,true),2*stride,0.0);
    if (seededCell(i)) {
      totals[active]=seed;
      if (spectral) {
        auto* bins=Waves(cell,true)+active*stride;
        if (prescribed) bins[bin]=seed;
        else {
          const auto total=R::SupportedSlabBand(-1).shapeIntegralPerM;
          for (int k=0;k<stride;++k) bins[k]=seed*R::SupportedSlabBand(k).shapeIntegralPerM/total;
        }
      }
    }
    if (duplex && i==target) {
      totals[1-active]=seed;
      if (spectral) Waves(cell,true)[(1-active)*stride+bin]=seed;
    }
    auto* density=cell->GetDatum_ptr(W::WaveEnergyDensity);
    const auto actualVolume=FieldLine::FluxTubeGeometry::SegmentVolumeM3(cell,0);
    density[0]=totals[0]/actualVolume;
    density[1]=totals[1]/actualVolume;
    density[2]=seededCell(i) && !duplex ? branch : 0;
  }

  const double speed=2e6;
  const long double momentum=mass*static_cast<long double>(speed)/
      std::sqrt(1-std::pow(speed/SpeedOfLight,2));
  const int smokeParticles=peer ? 2 : prescribed ? 1 : workerCells ? 768 : 96;
  const double globalWeight=feedback ? sepDensity*volume : prescribed ? 1e11 : 1e12;
  PIC::ParticleWeightTimeStep::GlobalParticleWeight[0]=globalWeight;
  PIC::ParticleWeightTimeStep::GlobalTimeStep[0]=dt;
  PIC::ParticleWeightTimeStep::GlobalTimeStepInitialized=true;
  auto* segment=line.GetSegment(target);
  std::vector<long> localParticles;
  std::vector<E::Velocity> gapVelocities;
  auto seedParticle=[&](D::B9Particle plan,E::Velocity velocity,double weightCorrection) {
    const int row=plan.segment;
    const auto idKey=plan.id;
    diagnostic.particles.push_back(std::move(plan));
    if(resume)return;
    auto* owner=line.GetSegment(row);
    if (owner->Thread!=PIC::ThisThread) return;
    const double coordinate=row+0.5;
    const long id=PB::GetNewParticle(owner->FirstParticleIndex);
    PB::SetI(0,id);
    PB::SetFieldLineId(0,id);
    PB::SetFieldLineCoord(coordinate,id);
    PB::SetVParallel(velocity.parallel,id);
    PB::SetVNormal(velocity.normal,id);
    PB::SetIndividualStatWeightCorrection(weightCorrection,id);
    double x[3];
    line.GetCartesian(x,coordinate);
    PB::SetX(x,id);
    A::InitializeParticleTransportStateWithIdentity(id,idKey);
    localParticles.push_back(id);
    if (gap) gapVelocities.push_back(velocity);
  };
  for (int i=0;!feedback && i<smokeParticles;++i) {
    D::B9Particle plan;
    plan.id=90010+i;
    plan.segment=(peer&&i==0)||(twoOwners&&i%2==1) ? other : target;
    if(workerCells)plan.segment=workerSegments[i%workerSegments.size()];
    plan.bin=spectral ? bin : -1;
    plan.requestTotalJ=peer && i==1 ? 2.0L*seed : request;
    if(checkpoint&&prescribed) {plan.requestId=plan.id;plan.requestInterval=1;}
    long double pitch=0.6L;
    if (!prescribed) {
      if (!All(E::BuildPitchMesh(diagnostic.frame,momentum,0.04,&plan.mesh).ok())) return result;
      const auto& grid=plan.mesh.pitch;
      if (edge) {
        // Find a shared internal spectral edge on each connected side.
        // Require binary64 encoding to decode just below the declared
        // pitch node, so a velocity-only interval lookup chooses the
        // predecessor state. Keep the physical node as the authority.
        const int sign=i%2==0 ? 1 : -1;
        const auto& links=plan.mesh.linkBin;
        for (std::size_t j=1;j<links.size();++j) {
          if (sign*grid[j]<=0 || links[j-1]<0 || links[j]<0 || links[j-1]==links[j]) continue;
          E::Orbit encoded;
          if (E::Decode(diagnostic.frame,E::Encode(diagnostic.frame,momentum,grid[j]),&encoded).ok() &&
              encoded.pitch>grid[j-1] && encoded.pitch<grid[j]) {
            plan.pitchState=j;
            break;
          }
        }
        if (!All(plan.pitchState!=0)) {
          result.message="B9 could not construct a binary64-ambiguous internal pitch edge";
          return result;
        }
      } else {
        const long double p=gap ? 0 : 0.4L+0.5L*i/(smokeParticles-1);
        plan.pitchState=std::lower_bound(grid.begin(),grid.end(),p)-grid.begin();
      }
      pitch=grid[plan.pitchState];
    }
    const auto velocity=E::Encode(diagnostic.frame,momentum,pitch);
    seedParticle(std::move(plan),velocity,1);
  }
  if (feedback) {
    // The independent continuum uses Gauss speed quadrature and dual-cell
    // fluxes. This native pilot instead stratifies the smooth shell across
    // midpoint speeds and native pitch nodes. Nonresonant particles give
    // zero work in both arms and are omitted from this contrast fixture.
    constexpr int speedCells=16;
    std::array<long double,speedCells> radial{};
    long double radialTotal=0;
    for (int i=0;i<speedCells;++i) {
      const long double x=-1+2.0L*(i+0.5L)/speedCells;
      const long double v=2e6L+2e5L*x;
      radial[i]=v*v*std::exp(-1/(1-x*x));
      radialTotal+=radial[i];
    }
    const long double anisotropy=mode.find("damping")!=std::string::npos ? -0.2L : 0.2L;
    std::uint64_t id=90010;
    for (int i=0;i<speedCells;++i) {
      const long double c=SpeedOfLight;
      const long double v=2e6L+2e5L*(-1+2.0L*(i+0.5L)/speedCells);
      const long double p=mass*v/std::sqrt(1-(v/c)*(v/c));
      E::PitchMesh mesh;
      if (!All(E::BuildPitchMesh(diagnostic.frame,p,0.025,&mesh).ok())) return result;
      for (std::size_t j=0;j<mesh.pitch.size();++j) {
        const auto mu=mesh.pitch[j];
        const long double left=j>0 && mesh.linkBin[j-1]>=0 ? mu-mesh.pitch[j-1] : 0;
        const long double right=j+1<mesh.pitch.size() && mesh.linkBin[j]>=0 ? mesh.pitch[j+1]-mu : 0;
        if (left+right==0) continue;
        const long double jacobian=diagnostic.frame.gamma*(1+diagnostic.frame.alfven*v*mu/(c*c));
        const double correction=radial[i]/radialTotal*(left+right)*(1+anisotropy*mu)*jacobian/
            (4*replicasPerNode);
        const auto velocity=E::Encode(diagnostic.frame,p,mu);
        for (int k=0;k<replicasPerNode;++k) {
          D::B9Particle plan;
          plan.id=id++;
          plan.segment=target;
          plan.mesh=mesh;
          plan.pitchState=j;
          seedParticle(std::move(plan),velocity,correction);
        }
      }
    }
  }
  const std::size_t particles=diagnostic.particles.size();
  auto particleK=[&]() {
    long double k=0;
    for (const long id:localParticles)
      k+=globalWeight*PB::GetIndividualStatWeightCorrection(id)*Kinetic(id,mass);
    MPI_Allreduce(MPI_IN_PLACE,&k,1,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    return k;
  };
  auto streaming=[&]() {
    long double flux=0;
    for (const auto id:localParticles)
      flux+=globalWeight*PB::GetIndividualStatWeightCorrection(id)*orientation*
          PB::GetVParallel(id)/volume;
    MPI_Allreduce(MPI_IN_PLACE,&flux,1,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    return flux;
  };
  auto magnetic=[&]() {
    long double value=0;
    for (int j=0;j<stride;++j) value+=Waves(segment,spectral)[active*stride+j];
    return value;
  };
  Scope scope;
  PIC::BC::UserDefinedParticleInjectionFunction=NoInjection;
  if (!All(D::SelectB9Diagnostic(&diagnostic).ok())) return result;
  const auto stageLocal=[&](bool firstOnly) {
    auto phase=Background::SnapshotStore::Instance().BeginParticleRead(epoch);
    for(auto id:localParticles) {
      A::ParticleContext particle;
      double duration=0;
      if(!A::LoadParticle(id,&particle).ok()||!A::PrepareParticleStep(&particle,dt,&duration).ok())
        return false;
      D::StageB9Particle(particle,duration);
      if(firstOnly)break;
    }
    return true;
  };
  if(checkpoint) {
    // Freeze the stationary background using the real host's analytic
    // provider, with its epoch and physical configuration fingerprint.
    Background::PrepareSnapshotForParticleStep();
    original[0]=seed;
    if(spectral) {
      original.fill(0);
      if(prescribed)original[bin]=seed;
      else for(int j=0;j<stride;++j)
        original[j]=seed*R::SupportedSlabBand(j).shapeIntegralPerM/R::SupportedSlabBand(-1).shapeIntegralPerM;
    }
  }
  std::uint64_t completed=0;
  if(resume) {
    const auto loaded=CP::LoadCollective(path,&completed);
    if(!loaded.ok()||completed!=1) {
      result.message=loaded.ok()?"B10 restored wrong committed interval":loaded.message;
      return result;
    }
    for(auto* cell=line.GetFirstSegment();cell;cell=cell->GetNext())
      for(long p=cell->FirstParticleIndex;p!=-1;p=PB::GetNext(p))localParticles.push_back(p);
    if(!All(Observe(context.artifactDirectory,"loaded",diagnostic,spectral)))return result;
  }
  if(refusal) {
    if(!All(Observe(context.artifactDirectory,"before",diagnostic,spectral)))return result;
    const bool open=role=="open-window-refusal",queued=role=="pending-queue-refusal";
    const bool moving=role=="moving-list-refusal",failed=role=="failed-batch-refusal";
    bool prepared=true;
    if(open)prepared=A::FreezeNativeDriverWindow().ok();
    if(queued||failed) {
      prepared=stageLocal(queued);
      if(!All(prepared)) {result.message="could not stage B10 cut probe";return result;}
      // Only segment 10 contains particles in the primary fixture. On
      // two ranks it is owned by rank 1, so rank 0 contributes an empty
      // queue and must receive the same refusal as its peer.
      prepared=D::B9CheckpointQueuesEmpty()==localParticles.empty();
      if(failed) {
        // Give the real driver a mismatched interval [host seconds].
        // It drains every proposal and rejects before publishing any
        // pitch, optical depth, magnetic J or source-work ledger.
        const auto batch=D::AdvanceB9(std::nextafter(dt,std::numeric_limits<double>::infinity()));
        prepared=prepared&&batch.code==Transport::StatusCode::InvalidParticleState&&
            (localParticles.empty()||
             batch.message.find("B9 proposal identity or incoming phase no longer matches")!=std::string::npos)&&
            D::B9CheckpointQueuesEmpty()&&!diagnostic.batchCommitted;
      }
    }
    if(!All(prepared)) {result.message="B10 cut probe could not establish its named state";return result;}
    long detached=-1,next=-1;
    if(moving && segment->Thread==PIC::ThisThread) {
      // Move the head from the joined list to the actual pending mover
      // list, keeping a single native owner. Tear down the probe only
      // after checking that the save left the pending link intact.
      detached=segment->FirstParticleIndex;
      next=PB::GetNext(detached);
      segment->FirstParticleIndex=next;
      if(next!=-1)PB::SetPrev(-1,next);
      PB::SetNext(-1,detached);
      segment->tempFirstParticleIndex=detached;
    }
    const bool save=role=="thread-refusal"||role=="save-refusal"||open||queued||moving||failed;
    const auto refused=save ? CP::SaveCollective(path,role=="save-refusal"?1:0) :
        role=="late-refusal" ? CP::Diagnostics::LoadWithPreparationProbe(path,&completed,
            [](const CP::Diagnostics::PreparedReplacement&) {
              return PIC::ThisThread==PIC::nTotalThreads-1 ?
                  Transport::Status::Error(Transport::StatusCode::InvalidParticleState,"B10 late owner veto") :
                  Transport::Status::Ok();
            }) : CP::LoadCollective(path,&completed);
    bool atomic=true;
    if(detached!=-1) {
      atomic=segment->tempFirstParticleIndex.load()==detached &&
          segment->FirstParticleIndex==next && PB::GetNext(detached)==-1;
      segment->tempFirstParticleIndex=-1;
      PB::SetNext(next,detached);
      if(next!=-1)PB::SetPrev(detached,next);
      segment->FirstParticleIndex=detached;
    }
    if(open)atomic=atomic&&A::NativeDriverWindowActive();
    if(queued)atomic=atomic&&D::B9CheckpointQueuesEmpty()==localParticles.empty();
    if(failed)atomic=atomic&&D::B9CheckpointQueuesEmpty()&&!diagnostic.batchCommitted;
    bool loadRefused=true;
    if(role=="thread-refusal") {
      const auto loaded=CP::LoadCollective(path,&completed);
      loadRefused=loaded.code==Transport::StatusCode::UnsupportedConfiguration&&
          loaded.message.find(refusalMarkers.at(role))!=std::string::npos;
    }
    if(!All(Observe(context.artifactDirectory,"after",diagnostic,spectral)))return result;
    bool pass=!refused.ok()&&refused.message.find(refusalMarkers.at(role))!=std::string::npos&&completed==0;
    pass=pass&&loadRefused&&atomic&&diagnostic.completed==0;
    if((!recovery.empty()||role=="late-refusal")&&All(pass)) {
      const auto recovered=CP::LoadCollective(recovery.empty()?path:recovery,&completed);
      pass=recovered.ok()&&completed==1;
      if(All(pass))pass=Observe(context.artifactDirectory,"recovered",diagnostic,spectral);
      else result.metrics.push_back({"retry_failed",1,0,"=","boolean"});
    }
    result.status=All(pass)?Status::Pass:Status::Fail;
    result.message=refused.message;
    return result;
  }
  if(checkpoint) {
    const auto observe=[&](const std::string& label) {
      return All(Observe(context.artifactDirectory,label,diagnostic,spectral));
    };
    const auto cellMagnetic=[&](int cell) {
      const auto* values=Waves(line.GetSegment(cell),spectral);
      long double total=0;
      for(int j=0;j<2*stride;++j)total+=values[j];
      return total;
    };
    bool pass=true;
    long double maximumRateError=0,staleMargin=0,maximumResidual=0;
    for(std::uint64_t step=completed+1;step<=2;++step) {
      const long double before[2]={cellMagnetic(target),cellMagnetic(other)};
      long double totalBefore=0;
      for(int cell=0;cell<cells;++cell)totalBefore+=cellMagnetic(cell);
      std::array<double,cells*R::SpectralBins> oldBins{};
      for(int cell=0;cell<cells;++cell)
        std::copy_n(Waves(line.GetSegment(cell),spectral)+active*stride,stride,
                    oldBins.begin()+cell*stride);
      const auto initial=particleK();
      long double rate=0,stale=0;
      if(diagnostic.mode==D::B9Mode::Coupled||diagnostic.mode==D::B9Mode::FrozenWaves) {
        if(segment->Thread==PIC::ThisThread) {
          E::FrozenWaves waveState;
          waveState.resolved=spectral;
          waveState.volumeM3=FieldLine::FluxTubeGeometry::SegmentVolumeM3(segment,0);
          std::copy_n(Waves(segment,spectral)+active*stride,stride,waveState.magneticJ.begin());
          const auto& first=diagnostic.particles.front();
          const auto current=B9Oracle::ExpectedRates(background,first.mesh,waveState,first.pitchState);
          waveState.magneticJ=original;
          const auto seeded=B9Oracle::ExpectedRates(background,first.mesh,waveState,first.pitchState);
          rate=current.leftPerS+current.rightPerS;
          stale=seeded.leftPerS+seeded.rightPerS;
          if(step==2&&(mode=="coupled"||twoOwners)) {
            // Read the same particle, mesh index and outgoing links for both
            // host hazards (s^-1). The only changed operand is magnetic J.
            // The external runner checks these operands against the frozen
            // preflight before accepting either rate comparison.
            const auto& links=first.mesh.linkBin;
            const auto pitch=first.pitchState;
            const int left=pitch>0?links.at(pitch-1):-1;
            const int right=pitch<links.size()?links.at(pitch):-1;
            std::ofstream probe(context.artifactDirectory+"/b10-rate-"+
                                std::to_string(PIC::ThisThread)+".txt");
            probe<<std::setprecision(std::numeric_limits<long double>::max_digits10)
                 <<first.id<<' '<<first.segment<<' '<<pitch<<' '<<left<<' '<<right<<' '
                 <<rate<<' '<<stale<<' '<<(rate>0?std::abs(stale-rate)/rate:0)<<'\n';
            probe.close();
            pass=pass&&probe.good();
          }
        }
        MPI_Allreduce(MPI_IN_PLACE,&rate,1,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
        MPI_Allreduce(MPI_IN_PLACE,&stale,1,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      }
      amps_time_step();
      const auto& receipt=diagnostic.last;
      const auto finalK=particleK();
      const auto work=finalK-initial;
      const auto primaryWork=cellMagnetic(target)-before[0];
      const auto peerWork=cellMagnetic(other)-before[1];
      long double totalAfter=0;
      for(int cell=0;cell<cells;++cell)totalAfter+=cellMagnetic(cell);
      const auto residual=work+2*(totalAfter-totalBefore)-receipt.externalHoldingJ;
      // Independent velocity squared readback gives the represented kinetic
      // change in J. Magnetic storage is half of the total Alfvén work.
      // Scale the arithmetic bound by the actual kinetic/magnetic operands.
      const auto operandBound=64*std::numeric_limits<double>::epsilon()*
          (initial+finalK+2*(totalBefore+totalAfter));
      pass=pass&&std::abs(residual)<=operandBound&&receipt.particles==particles&&
          diagnostic.completed==step&&D::B9CheckpointQuiescent();
      if(!prescribed) {
        // From the actual committed pitch links, independently derive each
        // bin's magnetic payment. In the wave frame p' is constant, so
        // delta K = gamma_A v_A p' (mu_to-mu_from) per physical proton.
        // Magnetic storage receives -w delta K/2. The frozen case accounts
        // for that work externally and leaves the wave bins unchanged.
        std::array<long double,cells*R::SpectralBins> predicted{};
        const long double vA=background.magneticFieldT/std::sqrt(
            static_cast<long double>(background.permeability)*background.massDensityKgPerM3);
        const long double ratio=vA/background.lightSpeedMPerS;
        const long double gamma=1/std::sqrt(1-ratio*ratio);
        for(const auto& entry:diagnostic.observedEvents) {
          const auto& orbit=diagnostic.particles.at(entry.particleId-90010);
          const auto& mark=entry.link;
          const int expectedBin=orbit.mesh.linkBin.at(std::min(mark.from,mark.to));
          if(expectedBin!=mark.bin||expectedBin<0||expectedBin>=R::SpectralBins) {
            pass=false;
            continue;
          }
          const auto index=orbit.segment*stride+(spectral?expectedBin:0);
          if(diagnostic.mode!=D::B9Mode::FrozenWaves)
            predicted[index]-=globalWeight*gamma*vA*orbit.mesh.momentum*
                (orbit.mesh.pitch[mark.to]-orbit.mesh.pitch[mark.from])/2;
        }
        unsigned long long observed=diagnostic.observedEvents.size();
        MPI_Allreduce(MPI_IN_PLACE,&observed,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
        pass=pass&&observed==receipt.events;
        for(int cell=0;cell<cells;++cell) {
          if(line.GetSegment(cell)->Thread!=PIC::ThisThread)continue;
          const double* newBins=Waves(line.GetSegment(cell),spectral)+active*stride;
          for(int j=0;j<stride;++j) {
            const auto i=cell*stride+j;
            const auto delta=static_cast<long double>(newBins[j])-oldBins[i];
            const auto bound=64*std::numeric_limits<double>::epsilon()*
                (oldBins[i]+newBins[j]+std::abs(predicted[i]));
            pass=pass&&std::abs(delta-predicted[i])<=bound&&
                (predicted[i]!=0||delta==0)&&newBins[j]>=0&&
                Waves(line.GetSegment(cell),spectral)[(1-active)*stride+j]==0;
          }
        }
      }
      maximumResidual=std::max(maximumResidual,std::abs(residual));
      pass=pass&&std::abs(receipt.firstParticleRatePerS-rate)<=B9Oracle::RateRelativeTolerance*rate;
      if(rate>0) {
        maximumRateError=std::max(maximumRateError,std::abs(receipt.firstParticleRatePerS-rate)/rate);
        if(step==2)staleMargin=std::abs(stale-rate)/rate;
      }
      if(step==2&&(mode=="coupled"||twoOwners))
        pass=pass&&staleMargin>=1000*B9Oracle::RateRelativeTolerance;
      if(twoOwners&&step==1)pass=pass&&primaryWork!=0&&peerWork!=0;
      if(role=="openmp") {
#ifdef _OPENMP
        pass=pass&&static_cast<int>(diagnostic.observedWorkers.size())==omp_get_max_threads();
#else
        pass=false;
#endif
      }
      if(prescribed&&step==1)pass=pass&&receipt.events==1&&
          std::abs(work+request)<=operandBound&&std::abs(2*primaryWork-request)<=operandBound;
      if((prescribed&&step==2)||mode=="off"||gap)
        pass=pass&&receipt.events==0&&work==0&&primaryWork==0&&peerWork==0;
      if(step==1) {
        if(!observe("cut"))return result;
        if(write) {
          const auto saved=CP::SaveCollective(path,step);
          if(!saved.ok()) {result.message=saved.message;return result;}
          if(!observe("after-save"))return result;
        }
      }
    }
    if(!observe("final"))return result;
    result.status=All(pass)?Status::Pass:Status::Fail;
    result.message=pass ? "B10 host intervals and independent arithmetic checks completed" :
        "B10 rate sensitivity, signed ledger, or exactly-once exchange check failed";
    result.metrics={{"stale_rate_margin",static_cast<double>(staleMargin),0,"reported","1"},
        {"rate_error",static_cast<double>(maximumRateError),1e-13,"<=","1"},
        {"kinetic_wave_residual",static_cast<double>(maximumResidual),0,"reported","J"}};
    return result;
  }
  if (peer || duplex) {
    auto snapshot=[&]() {
      // Persist the actual encoded native particles and both energy owners
      // and views. The direct wave driver can return its typed failure to
      // this test before the full host applies its fatal-error policy.
      std::vector<PB::byte> particlesBefore;
      std::vector<double> wavesBefore;
      for (auto id:localParticles) {
        const auto* begin=PB::GetParticleDataPointer(id);
        particlesBefore.insert(particlesBefore.end(),begin,begin+PB::ParticleDataLength);
      }
      for (int cell=0;cell<cells;++cell) {
        auto* p=line.GetSegment(cell);
        for (const auto* data:{Waves(p,false),p->GetDatum_ptr(W::WaveEnergyDensity)})
          wavesBefore.insert(wavesBefore.end(),data,data+(data==Waves(p,false) ? 2 : 3));
        if (spectral) {
          const auto* bins=Waves(p,true);
          wavesBefore.insert(wavesBefore.end(),bins,bins+2*stride);
        }
      }
      return std::make_pair(std::move(particlesBefore),std::move(wavesBefore));
    };
    const auto before=snapshot();
    Background::PrepareSnapshotForParticleStep();
    if (!All(stageLocal(false))) {
      result.message="could not stage B9 negative driver fixture";
      return result;
    }
    const double noShock=std::numeric_limits<double>::quiet_NaN();
    const auto refused=D::Advance(dt,noShock,noShock);
    const auto expected=peer ? Transport::StatusCode::UnresolvedCoefficient :
        Transport::StatusCode::UnsupportedConfiguration;
    const bool unchanged=before==snapshot() && diagnostic.last.particles==0 && diagnostic.last.events==0;
    result.configuration={"b9_mode="+mode,"direct quiescent driver refusal"};
    result.metrics.push_back({"typed_refusal",refused.code==expected ? 1.0 : 0.0,1,"=","boolean"});
    result.metrics.push_back({"published_bytes_unchanged",unchanged ? 1.0 : 0.0,1,"=","boolean"});
    result.status=All(unchanged && refused.code==expected) ? Status::Pass : Status::Fail;
    result.message=result.status==Status::Pass ? "B9 refused the staged batch before publication" :
        "B9 negative control returned "+refused.message;
    return result;
  }
  const long double initialK=particleK(), initialWave=magnetic();
  const long double initialStreaming=streaming();
  const int steps=feedback ? static_cast<int>(2400/dt) : prescribed ? 1 : 2;
  long double holding=0, budget=0;
  std::uint64_t events=0;
  bool pass=true, ratesPass=true;
  long double maxRateRelativeError=0;
  std::ostringstream trace;
  trace<<std::setprecision(19)<<"interval,particle_change_total_j,wave_change_magnetic_j,holding_total_j,events,streaming_change_per_m2_s,first_particle_rate_per_s,reference_first_particle_rate_per_s\n";
  std::ostringstream binTrace;
  binTrace<<std::setprecision(19)<<"interval,bin,magnetic_j_before,magnetic_j_after\n";
  for (int step=0;step<steps;++step) {
    E::FrozenWaves snapshot;
    snapshot.resolved=spectral;
    snapshot.volumeM3=FieldLine::FluxTubeGeometry::SegmentVolumeM3(segment,0);
    std::copy_n(Waves(segment,spectral)+active*stride,stride,snapshot.magneticJ.begin());
    long double rate=0;
    if (diagnostic.mode==D::B9Mode::Coupled || diagnostic.mode==D::B9Mode::FrozenWaves) {
      const auto& first=diagnostic.particles.front();
      const bool owns=segment->Thread==PIC::ThisThread;
      if (owns) {
        // Replay the owner snapshot on the same pitch node with the
        // independent clock and slab integral. Compare the hazard in
        // s^-1 before the small clock signal can round away in E_B.
        const auto expected=B9Oracle::ExpectedRates(background,first.mesh,snapshot,first.pitchState);
        rate=expected.leftPerS+expected.rightPerS;
      }
      MPI_Allreduce(MPI_IN_PLACE,&rate,1,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    }
    amps_time_step();
    const auto& receipt=diagnostic.last;
    holding+=receipt.externalHoldingJ;
    budget+=receipt.toleranceJ;
    events+=receipt.events;
    const auto kinetic=particleK();
    const long double rateError=std::abs(receipt.firstParticleRatePerS-rate);
    ratesPass=ratesPass && rateError<=B9Oracle::RateRelativeTolerance*rate;
    if (rate>0) maxRateRelativeError=std::max(maxRateRelativeError,rateError/rate);
    pass=pass && receipt.particles==static_cast<std::uint64_t>(particles) &&
        A::PendingWaveContributionsEmpty() &&
        std::abs(kinetic-initialK+2*(magnetic()-initialWave)-holding)<=budget;
    if (gap) {
      // Gap occupants may stream. Their velocity, wave energy, and
      // accumulated resonant work must remain unchanged at each step.
      pass=pass && rate==0 && receipt.events==0 && receipt.particleJ==0 && receipt.magneticJ==0;
      for (std::size_t i=0;i<localParticles.size();++i)
        pass=pass && PB::GetVParallel(localParticles[i])==gapVelocities[i].parallel &&
            PB::GetVNormal(localParticles[i])==gapVelocities[i].normal;
    }
    const auto flux=streaming();
    trace<<step<<','<<receipt.particleJ<<','<<receipt.magneticJ<<','<<receipt.externalHoldingJ
         <<','<<receipt.events<<','<<flux-initialStreaming<<','<<receipt.firstParticleRatePerS<<','<<rate<<'\n';
    const auto* updated=Waves(segment,spectral)+active*stride;
    for (int j=0;j<stride;++j) {
      if (prescribed && spectral && j!=bin) pass=pass && updated[j]==snapshot.magneticJ[j];
      if (gap) pass=pass && updated[j]==snapshot.magneticJ[j];
      pass=pass && updated[j]>=0 && Waves(segment,spectral)[(1-active)*stride+j]==0;
      if (snapshot.magneticJ[j]!=0 || updated[j]!=0)
        binTrace<<step<<','<<(spectral ? j : -1)<<','<<snapshot.magneticJ[j]<<','<<updated[j]<<'\n';
    }
  }
  const long double particleChange=particleK()-initialK;
  const long double waveChange=magnetic()-initialWave;
  const long double streamingChange=streaming()-initialStreaming;
  if (prescribed) pass=pass && std::abs(particleChange+request)<=budget &&
      std::abs(2*waveChange-request)<=budget && events==1;
  else if (mode=="off" || gap) pass=pass && particleChange==0 && waveChange==0 && holding==0 && events==0;
  else pass=pass && events>0 && (diagnostic.mode==D::B9Mode::FrozenWaves ?
      waveChange==0 : waveChange!=0 && holding==0);
  const long double residual=particleChange+2*waveChange-holding;
  if (prescribed) {
    // Consume the only source record, remove the fixture particle, and
    // advance the same host again. The signed request must never replay.
    for (auto id:localParticles) PB::DeleteParticle(id);
    localParticles.clear();
    segment->FirstParticleIndex=-1;
    const auto beforeEmpty=magnetic();
    amps_time_step();
    const auto& empty=diagnostic.last;
    pass=pass && empty.events==0 && empty.particles==0 && empty.magneticJ==0 &&
        empty.particleJ==0 && beforeEmpty==magnetic();
  }
  result.metrics.push_back({"particle_work_j",static_cast<double>(particleChange),0,"reported","J"});
  result.metrics.push_back({"magnetic_work_j",static_cast<double>(waveChange),0,"reported","J"});
  result.metrics.push_back({"signed_energy_residual_abs_j",static_cast<double>(std::abs(residual)),
      static_cast<double>(budget),"<=","J"});
  result.metrics.push_back({"events",static_cast<double>(events),0,"reported","count"});
  result.metrics.push_back({"streaming_change_per_m2_s",static_cast<double>(streamingChange),0,"reported","m^-2 s^-1"});
  result.metrics.push_back({"particles",static_cast<double>(particles),0,"reported","count"});
  result.metrics.push_back({"independent_rate_relative_error",static_cast<double>(maxRateRelativeError),
      static_cast<double>(B9Oracle::RateRelativeTolerance),"<=","1"});
  result.configuration={spectral ? "representation=wave-number-resolved" : "representation=integrated",
      "b9_mode="+mode};
  Output::ArtifactMetadata metadata;
  metadata.schemaVersion="srcsep-b9-native-trace-v2";
  metadata.recordCount=steps;
  metadata.configurationFingerprint=Background::CurrentConfigurationFingerprint();
  const auto artifact="b9-native-rank-"+std::to_string(PIC::ThisThread)+".csv";
  const auto io=Output::WriteTransactional(context.artifactDirectory,artifact,trace.str(),metadata);
  if (!All(io.status.ok())) {
    result.message=io.status.ok() ? "a peer could not write the B9 native trace" : io.status.message;
    return result;
  }
  result.artifacts.push_back(context.artifactDirectory+"/"+artifact);
  const auto binPayload=binTrace.str();
  metadata.schemaVersion="srcsep-b9-native-bins-v1";
  metadata.recordCount=std::count(binPayload.begin(),binPayload.end(),'\n')-1;
  const auto binArtifact="b9-native-bins-rank-"+std::to_string(PIC::ThisThread)+".csv";
  const auto binIo=Output::WriteTransactional(context.artifactDirectory,binArtifact,binPayload,metadata);
  if (!All(binIo.status.ok())) {
    result.message=binIo.status.ok() ? "a peer could not write the B9 native bin trace" : binIo.status.message;
    return result;
  }
  result.artifacts.push_back(context.artifactDirectory+"/"+binArtifact);
  const bool nativeChecks=All(pass), clockChecks=All(ratesPass);
  result.status=nativeChecks && clockChecks ? Status::Pass : Status::Fail;
  result.message=!clockChecks ? "B9 native link rate disagrees with independent physical clocks" :
      !nativeChecks ? "B9 native particle/wave ledger, occupancy or control mismatch" :
      "B9 native particle and wave readback agree";
  return result;
}

} // namespace

Descriptor B9NativeDescriptor() {
  Descriptor descriptor;
  descriptor.id="B9N01";
  descriptor.name="Legacy signed finite particle-wave exchange";
  descriptor.group="legacy-two-wave-native";
  descriptor.description="Run a stationary native FTE-Dmumu exchange through the particle and wave owners.";
  descriptor.initialization=InitializationLevel::NativeStorage;
  descriptor.runtime=RuntimeClass::Extended;
  descriptor.tags={"native-process-exclusive"};
  descriptor.seedCapability=SeedCapability::FixedContract;
  descriptor.repeatSupported=false;
  descriptor.seedPolicy="stable physical proton identities";
  descriptor.stateIsolation="fresh process and explicit B9 fixture";
  descriptor.supportedBuildModes="CPU native integrated and resolved legacy owners";
  descriptor.callback=[] {return RunNative(false);};
  return descriptor;
}

Descriptor B10NativeDescriptor() {
  auto descriptor=B9NativeDescriptor();
  descriptor.id="B10N01";
  descriptor.name="Stationary legacy committed workflow restart";
  descriptor.description="Advance the native legacy workflow, write at the committed cut and continue, or load and resume.";
  descriptor.stateIsolation="fresh process and explicit B10 role";
  descriptor.callback=[] {
    std::ifstream input(GetExecutionContext().inputPath);
    std::string schema;
    if(input>>schema && schema=="srcsep-b10-history-v1")return RunB10HistoricalRestart();
    return RunNative(true);
  };
  return descriptor;
}

} }
