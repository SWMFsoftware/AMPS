#include "legacy_b9_exchange.h"

#include "legacy_b8_source.h"
#include "polarized_wave_native_adapter.h"
#include "turbulence_production_adapter.h"
#include "util/sep_turbulence_core.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <iomanip>
#include <sstream>
#include <unordered_map>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace SEP { namespace Turbulence { namespace PICAdapter {
namespace {

namespace A = Transport::PICAdapter;
namespace PB = PIC::ParticleBuffer;
namespace FL = PIC::FieldLine;
namespace W = AlfvenTurbulence_Kolmogorov;
namespace SW = W::WaveNumberResolved;
namespace E = LegacyExchange;
using Transport::Status;
using Transport::StatusCode;

struct Candidate {
  Status status;
  A::ParticleContext before, after;
  A::ParticlePublication publication;
  std::size_t index = 0, nextPitch = 0;
  std::uint64_t events = 0;
  int cell = -1;
  E::WorkByBin magnetic{};
  long double particleJ = 0, toleranceJ = 0;
  long double opticalDepth = 0;
  long double firstParticleRatePerS = 0;
  std::vector<E::ScatterEvent> observedEvents;
  int worker = 0;
};

B9Diagnostic* selected = nullptr;
std::vector<std::vector<Candidate>> queues;

bool All(bool local) {
  int value=local;
  MPI_Allreduce(MPI_IN_PLACE,&value,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  return value!=0;
}

Status Refuse(StatusCode code,const char* message) { return Status::Error(code,message); }

// Return the same refusal type on every replica, including a rank with no
// local particle proposals. A failed batch never enters the write block.
Status Collective(Status local) {
  int refusing = local.ok() ? PIC::nTotalThreads : PIC::ThisThread;
  MPI_Allreduce(MPI_IN_PLACE,&refusing,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  if (refusing == PIC::nTotalThreads) return Status::Ok();
  int code=static_cast<int>(local.code);
  MPI_Bcast(&code,1,MPI_INT,refusing,MPI_GLOBAL_COMMUNICATOR);
  return PIC::ThisThread == refusing ? local :
      Refuse(static_cast<StatusCode>(code),"peer refused B9 exchange before commit");
}

double* Waves(FL::cFieldLineSegment* cell,bool spectral) {
  return cell->GetDatum_ptr(spectral ? SW::SpectralWaveEnergy : W::CellIntegratedWaveEnergy);
}

bool Compatible() {
  const auto& configuration=ActiveConfiguration();
  return A::CurrentRunPurpose()==A::RunPurpose::ControlledDiagnostic &&
      Background::ConfiguredProvider()==Background::Provider::Analytic &&
      FL::nFieldLine==1 && PIC::nTotalSpecies==1 &&
      W::ActiveFlag && EvolvesLocally(configuration.source) &&
      !configuration.advectionEnabled && !configuration.reflectionEnabled &&
      !configuration.cascadeEnabled && !configuration.shockInjectionEnabled &&
      configuration.coupling==CouplingPolicy::Disabled && !W::ParticleCouplingMode &&
      !B8SourceDiagnosticActive() && !AccountAdiabaticCoolingFlag;
}

Candidate Propose(const A::ParticleContext& before,double durationS) {
  Candidate result;
  result.before=before;
  result.after=before;
  const auto& inputs=selected->particles;
  const auto& frame=selected->frame;
  const auto found=std::lower_bound(inputs.begin(),inputs.end(),before.stableParticleId,
      [](const B9Particle& p,std::uint64_t id){return p.id<id;});
  if (found==inputs.end() || found->id!=before.stableParticleId ||
      before.state.fieldLineId!=0 || before.consumesPendingBirth ||
      !(durationS>0) || before.state.coordinate<0 ||
      static_cast<int>(before.state.coordinate)!=found->segment) {
    result.status=Refuse(StatusCode::UnsupportedConfiguration,
        "B9 requires a certified in-cell initial-condition cohort");
    return result;
  }
  result.index=found-inputs.begin();
  result.cell=found->segment;
  // This operator is authorized only for a straight homogeneous stationary
  // proton cell. Check actual endpoint data before using the declared frame.
  double direction[3];
  before.segment->GetDir(direction);
  for (auto* vertex:{before.segment->GetBegin(),before.segment->GetEnd()}) {
    double magnetic[3],flow[3];
    vertex->GetMagneticField(magnetic);
    vertex->GetPlasmaVelocity(flow);
    for (int i=0;i<3;++i)
      if (flow[i]!=0 || !(std::abs(magnetic[i]-frame.orientation*frame.plasma.magneticFieldT*direction[i])<=
          64*std::numeric_limits<double>::epsilon()*frame.plasma.magneticFieldT)) {
        result.status=Refuse(StatusCode::UnsupportedConfiguration,"B9 native plasma is outside its stationary frame");
        return result;
      }
  }
  double density=0;
  before.segment->GetPlasmaDensity(0.5,density);
  if (!(std::abs(density*frame.plasma.protonMassKg-frame.plasma.massDensityKgPerM3)<=
      64*std::numeric_limits<double>::epsilon()*frame.plasma.massDensityKgPerM3)) {
    result.status=Refuse(StatusCode::UnsupportedConfiguration,"B9 native density differs from the transaction frame");
    return result;
  }
  const E::Velocity initial(before.state.vParallelMPerS,before.state.vNormalMPerS);
  const bool spectral=SW::IsActive();
  const std::size_t count=spectral ? LegacyRates::SpectralBins : 1;
  const double* data=Waves(before.segment,spectral);
  if (!data) {
    result.status=Refuse(StatusCode::InvalidParticleState,"B9 wave owner is absent");
    return result;
  }
  const double* branch = data+(frame.branch>0 ? 0 : count);
  E::Orbit incoming;
  result.status=E::Decode(frame,initial,&incoming);
  if (!result.status.ok()) return result;

  E::Velocity velocity=initial;
  long double distance=initial.parallel*static_cast<long double>(durationS);
  long double minDistance=std::min(0.0L,distance), maxDistance=std::max(0.0L,distance);
  if (selected->mode==B9Mode::PrescribedTransfer) {
    if ((spectral && (found->bin<0 || found->bin>=static_cast<int>(count))) ||
        (!spectral && found->bin!=-1)) {
      result.status=Refuse(StatusCode::InvalidArgument,"B9 proposed bin disagrees with owner");
      return result;
    }
    const int j=spectral ? found->bin : 0;
    if (found->requestId && !found->requestConsumed &&
        found->requestInterval!=selected->completed+1) {
      result.status=Refuse(StatusCode::InvalidParticleState,"B9 prescribed request belongs to a different host interval");
      return result;
    }
    const long double requestJ=found->requestConsumed ? 0 : found->requestTotalJ;
    const auto proposal=E::Propose(frame,initial,before.statisticalWeight,found->bin,
                                  branch[j],requestJ);
    result.status=proposal.status;
    if (!result.status.ok()) return result;
    if (proposal.outcome==E::Outcome::Unresolved || proposal.outcome==E::Outcome::Resolution) {
      result.status=Refuse(StatusCode::UnresolvedCoefficient,"B9 prescribed transfer is unresolved");
      return result;
    }
    velocity=proposal.velocity;
    result.magnetic[j]=static_cast<long double>(proposal.magneticJ)-branch[j];
    result.events=proposal.outcome==E::Outcome::Applied ? 1 : 0;
  } else if (selected->mode!=B9Mode::ExchangeOff) {
    const auto& mesh=found->mesh;
    const auto pitch=found->pitchState;
    const long double phaseError=64*std::numeric_limits<double>::epsilon();
    if (pitch>=mesh.pitch.size() ||
        std::abs(incoming.pitch-mesh.pitch[pitch])>phaseError ||
        std::abs(incoming.momentum-mesh.momentum)>phaseError*mesh.momentum) {
      result.status=Refuse(StatusCode::InvalidParticleState,"B9 encoded orbit and pitch state disagree");
      return result;
    }
    E::FrozenWaves waves;
    waves.resolved=spectral;
    waves.volumeM3=FieldLine::FluxTubeGeometry::SegmentVolumeM3(before.segment,0);
    std::copy_n(branch,count,waves.magneticJ.begin());
    std::vector<E::LinkRates> rates;
    result.status=E::RateTable(frame,mesh,waves,&rates);
    if (!result.status.ok()) return result;
    if (result.index==0)
      result.firstParticleRatePerS=rates[pitch].leftPerS+rates[pitch].rightPerS;
    std::uint64_t interval=0;
    Transport::KeyedRandomStream rng(A::CampaignRandomSeed,before.stableParticleId,8,0);
    result.status=A::ResumeRandomStream(before,A::StochasticOperator::Dmumu,&rng,&interval);
    if (!result.status.ok()) return result;
    const auto stepped=E::Scatter(frame,mesh,rates,pitch,before.statisticalWeight,durationS,rng,
        found->opticalDepth,(selected->restartEnabled||selected->observeEvents)?
            &result.observedEvents:nullptr);
    result.status=stepped.status;
    if (!result.status.ok()) return result;
    result.nextPitch=stepped.state;
    result.opticalDepth=stepped.remainingOpticalDepth;
    result.events=stepped.events;
    result.magnetic=stepped.magneticChangeJ;
    if (!spectral) {
      long double total=0;
      for (const auto change:result.magnetic) total+=change;
      result.magnetic.fill(0);
      result.magnetic[0]=total;
    }
    if (stepped.state!=pitch) velocity=E::Encode(frame,mesh.momentum,mesh.pitch[stepped.state]);
    distance=stepped.displacementM;
    minDistance=stepped.minimumDisplacementM;
    maxDistance=stepped.maximumDisplacementM;
    if (interval==std::numeric_limits<std::uint64_t>::max()) {
      result.status=Refuse(StatusCode::StepUnderflow,"B9 accepted interval counter exhausted");
      return result;
    }
    result.status=A::StageRandomStream(&result.after,A::StochasticOperator::Dmumu,rng,interval+1);
    if (!result.status.ok()) return result;
  }
  E::Orbit outgoing;
  result.status=E::Decode(frame,velocity,&outgoing);
  if (!result.status.ok()) return result;
  result.particleJ=before.statisticalWeight*(outgoing.kinetic-incoming.kinetic);
  result.toleranceJ=E::ReadbackAllowance(before.statisticalWeight,incoming,outgoing,0);
  long double balance=result.particleJ;
  for (const auto change:result.magnetic) balance+=2*change;
  if (std::abs(balance)>result.toleranceJ) {
    result.status=Refuse(StatusCode::UnresolvedCoefficient,"B9 encoded particle and wave energy disagree");
    return result;
  }

  // This admission excludes crossing either cell face. Publish the actual
  // piecewise signed streaming position with the stochastic proposal.
  result.after.state.vParallelMPerS=velocity.parallel;
  result.after.state.vNormalMPerS=velocity.normal;
  const long double length=before.segment->GetLength();
  if (!(length>0 && std::isfinite(length))) {
    result.status=Refuse(StatusCode::InvalidParticleState,"B9 has invalid segment length");
    return result;
  }
  const double end=before.state.coordinate+static_cast<double>(distance/length);
  if (!(end>result.cell && end<result.cell+1.0 &&
        before.state.coordinate+minDistance/length>result.cell &&
        before.state.coordinate+maxDistance/length<result.cell+1.0L)) {
    result.status=Refuse(StatusCode::OutOfDomain,"B9 attempted to leave its admitted interior cell");
    return result;
  }
  result.after.state.coordinate=end;
  result.status=A::PrepareParticlePublication(result.after,&result.publication);
  return result;
}

} // namespace

bool B9DiagnosticActive() { return selected!=nullptr; }
const B9Diagnostic* B9CheckpointOwner() {
  return selected && selected->restartEnabled ? selected : nullptr;
}
bool B9CheckpointQueuesEmpty() {
  return std::all_of(queues.begin(),queues.end(),[](const auto& queue){return queue.empty();});
}
bool B9CheckpointQuiescent() {
  return selected && selected->batchCommitted && B9CheckpointQueuesEmpty();
}
void CommitB9Checkpoint(B9Diagnostic& prepared) noexcept {
  selected->particles.swap(prepared.particles);
  selected->last=prepared.last;
  selected->completed=prepared.completed;
  selected->batchCommitted=true;
  selected->observedEvents.clear();
  selected->observedWorkers.clear();
  selected->observedWorkerAssignments.clear();
}

Status SelectB9Diagnostic(B9Diagnostic* fixture) {
  if (!fixture) {
    selected=nullptr;
    queues.clear();
    return Status::Ok();
  }
  if (selected || !Compatible() || fixture->frame.plasma.protonMassKg!=PIC::MolecularData::GetMass(0) ||
      fixture->frame.plasma.protonChargeC!=PIC::MolecularData::GetElectricCharge(0) ||
      !A::PendingWaveContributionsEmpty())
    return Refuse(StatusCode::UnsupportedConfiguration,"B9 requires a fresh controlled native legacy configuration");
  const auto authority=Polarized::PICAdapter::LegacyMutationPreflight("B9 native exchange");
  if (!authority.ok()) return authority;
  if (SW::IsActive()) {
    const auto grid=Polarized::PICAdapter::LegacyFixedSpectralPreflight(ActiveConfiguration(),"B9 native exchange");
    if (!grid.ok()) return grid;
  }
  const auto& particles=fixture->particles;
  for (std::size_t i=0;i<particles.size();++i) {
    if (particles[i].id==0 || (i>0 && particles[i-1].id>=particles[i].id) ||
        particles[i].segment<=0 || particles[i].segment>=FL::FieldLinesAll[0].GetTotalSegmentNumber()-1)
      return Refuse(StatusCode::InvalidArgument,"B9 requires ordered unique identities in an interior cell");
    if (particles[i].requestId &&
        (!fixture->restartEnabled || fixture->mode!=B9Mode::PrescribedTransfer ||
         particles[i].requestInterval!=1 || particles[i].requestTotalJ==0 ||
         particles[i].requestConsumed))
      return Refuse(StatusCode::InvalidArgument,"B9 invalid persistent prescribed request");
  }
#ifdef _OPENMP
  queues.resize(omp_get_max_threads());
#else
  queues.resize(1);
#endif
  selected=fixture;
  return Status::Ok();
}

void StageB9Particle(const A::ParticleContext& before,double durationS) {
#ifdef _OPENMP
  const int worker=omp_get_thread_num();
#else
  const int worker=0;
#endif
  auto candidate=Propose(before,durationS);
  candidate.worker=worker;
  queues[worker].push_back(std::move(candidate));
}

Status AdvanceB9(double durationS, double* appliedMagneticJ) {
  // Draining staged proposals on failure does not make the host interval
  // a valid cut. A retry can publish this same interval and request.
  selected->batchCommitted=false;
  if (!All(Compatible() && durationS>0 && std::isfinite(durationS) &&
           selected->completed!=std::numeric_limits<std::uint64_t>::max() &&
           A::PendingWaveContributionsEmpty()))
    return Refuse(StatusCode::UnsupportedConfiguration,"B9 wave stage is incompatible with current native operators");
  auto& line = FL::FieldLinesAll[0];
  const int cells=line.GetTotalSegmentNumber();
  const bool spectral=SW::IsActive();
  const int count=spectral ? LegacyRates::SpectralBins : 1;
  const int active=selected->frame.branch>0 ? 0 : 1;
  const bool frozen=selected->mode==B9Mode::FrozenWaves;
  const auto background=Background::SnapshotStore::Instance().Current();
  std::vector<Candidate> pending;
  for (auto& queue:queues) {
    pending.insert(pending.end(),std::make_move_iterator(queue.begin()),std::make_move_iterator(queue.end()));
    queue.clear();
  }
  std::sort(pending.begin(),pending.end(),[](const Candidate& a,const Candidate& b) {
    return a.before.stableParticleId<b.before.stableParticleId;
  });
  std::unordered_map<std::uint64_t,long> live;
  Status local;
  std::vector<long double> changes(cells*count);
  std::vector<double> next(cells*count);
  std::vector<double> view(cells*2);
  for (int cell=0;cell<cells;++cell) {
    auto* segment=line.GetSegment(cell);
    if (segment->Thread!=PIC::ThisThread) continue;
    for (long id=segment->FirstParticleIndex;id!=-1;id=PB::GetNext(id)) {
      std::uint64_t identity=0;
      const auto status=A::ReadParticleIdentity(PB::GetParticleDataPointer(id),&identity);
      if (!status.ok() || !live.emplace(identity,id).second)
        local=Refuse(StatusCode::InvalidParticleState,"B9 live inventory has invalid or duplicate identity");
    }
  }
  B9Receipt receipt;
  std::vector<B9ObservedEvent> events;
  std::vector<int> workers;
  std::vector<std::pair<std::uint64_t,int>> workerAssignments;
  for (auto& p:pending) {
    if (!local.ok()) break;
    if (!p.status.ok()) {local=p.status;break;}
    const auto id=live.find(p.before.stableParticleId);
    if (!background || p.before.snapshotGeneration!=background->field_line_generation() ||
        p.before.moveDurationS!=durationS || id==live.end() || id->second!=p.before.pointer ||
        PB::GetParticleDataPointer(id->second)!=p.before.data ||
        PB::GetVParallel(id->second)!=p.before.state.vParallelMPerS ||
        PB::GetVNormal(id->second)!=p.before.state.vNormalMPerS ||
        PB::GetFieldLineCoord(id->second)!=p.before.state.coordinate) {
      local=Refuse(StatusCode::InvalidParticleState,"B9 proposal identity or incoming phase no longer matches");
      break;
    }
    live.erase(id);
    ++receipt.particles;
    receipt.events+=p.events;
    receipt.particleJ+=p.particleJ;
    receipt.toleranceJ+=p.toleranceJ;
    receipt.firstParticleRatePerS+=p.firstParticleRatePerS;
    for (int j=0;j<count;++j) changes[p.cell*count+j]+=p.magnetic[j];
    if(selected->restartEnabled && std::find(workers.begin(),workers.end(),p.worker)==workers.end())
      workers.push_back(p.worker);
    if (selected->observeWorkerAssignments)
      workerAssignments.emplace_back(p.before.stableParticleId,p.worker);
    if(selected->restartEnabled||selected->observeEvents) {
      for(const auto& link:p.observedEvents)events.push_back({p.before.stableParticleId,link});
    }
  }
  // A no-work direct driver interval is legal when there are no native
  // particles. A resident skipped by the mover is an explicit failure.
  if (local.ok() && !live.empty())
    local=Refuse(StatusCode::InvalidParticleState,"B9 has a live particle without a staged interval");

  for (int cell=0;local.ok() && cell<cells;++cell) {
    auto* segment=line.GetSegment(cell);
    const double* data=Waves(segment,spectral);
    if (!data || !Waves(segment,false) || !segment->GetDatum_ptr(W::WaveEnergyDensity)) {
      local=Refuse(StatusCode::InvalidParticleState,"B9 wave storage unavailable");
      break;
    }
    if (segment->Thread!=PIC::ThisThread) continue;
    for (int j=0;j<count;++j) {
      const double old=data[active*count+j];
      const double inactive=data[(1-active)*count+j];
      const long double proposed=old+(frozen ? 0.0L : changes[cell*count+j]);
      if (inactive!=0 || !(old>=0 && std::isfinite(old))) {
        local=Refuse(StatusCode::UnsupportedConfiguration,"B9 requires one occupied propagation branch");
        break;
      }
      if (!(proposed>=0 && proposed<=std::numeric_limits<double>::max())) {
        // Preserve the first failing owner bin before rejecting the entire
        // staged batch. Magnetic energies are in J. For an unfrozen arm
        // the proposed balance is old + delta, with delta = -sum(w dK)/2.
        std::ostringstream reason;
        reason << std::setprecision(std::numeric_limits<long double>::max_digits10)
               << "B9 batch exceeds available wave energy cell=" << cell << " bin=" << j
               << " old_J=" << old << " delta_J=" << changes[cell*count+j]
               << " proposed_J=" << proposed;
        local=Status::Error(StatusCode::UnresolvedCoefficient,reason.str());
        break;
      }
      next[cell*count+j]=static_cast<double>(proposed);
      receipt.magneticJ+=static_cast<long double>(next[cell*count+j])-old;
      receipt.toleranceJ+=128*std::numeric_limits<double>::epsilon()*(old+proposed);
    }
  }
  auto status=Collective(local);
  if (!status.ok()) return status;
  MPI_Allreduce(MPI_IN_PLACE,next.data(),cells*count,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  for (int cell=0;cell<cells;++cell) {
    long double total=0;
    for (int j=0;j<count;++j) total+=next[cell*count+j];
    const double v=FieldLine::FluxTubeGeometry::SegmentVolumeM3(line.GetSegment(cell),0);
    if (!(v>0 && std::isfinite(v))) {
      local=Refuse(StatusCode::InvalidParticleState,"B9 field-line volume is invalid");
      break;
    }
    view[2*cell]=static_cast<double>(total);
    view[2*cell+1]=view[2*cell]/v;
    if (!std::isfinite(view[2*cell+1])) {
      local=Refuse(StatusCode::InvalidParticleState,"B9 derived wave density overflows");
      break;
    }
  }
  status=Collective(local);
  if (!status.ok()) return status;
  long double energies[]={receipt.particleJ,receipt.magneticJ,receipt.toleranceJ,
                          receipt.firstParticleRatePerS};
  unsigned long long counts[]={receipt.particles,receipt.events};
  MPI_Allreduce(MPI_IN_PLACE,energies,4,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,counts,2,MPI_UNSIGNED_LONG_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  receipt.particleJ=energies[0];
  receipt.magneticJ=energies[1];
  receipt.toleranceJ=energies[2];
  receipt.firstParticleRatePerS=energies[3];
  receipt.particles=counts[0];
  receipt.events=counts[1];
  receipt.externalHoldingJ=frozen ? receipt.particleJ : 0;
  if (std::abs(receipt.particleJ+2*receipt.magneticJ-receipt.externalHoldingJ)>receipt.toleranceJ)
    return Refuse(StatusCode::UnresolvedCoefficient,"B9 closed-cell ledger cannot represent the proposed changes");

  // Every fallible decode, capacity check and collective is complete.
  // Publish all accepted particle bytes and then the common wave image.
  for (const auto& p:pending) {
    A::PublishPreparedParticle(p.after,p.publication);
    auto& particle=selected->particles[p.index];
    if (particle.requestId && p.events) particle.requestConsumed=true;
    if (selected->mode==B9Mode::Coupled || frozen) {
      particle.pitchState=p.nextPitch;
      particle.opticalDepth=p.opticalDepth;
    }
  }
  for (int cell=0;cell<cells;++cell) {
    auto* segment=line.GetSegment(cell);
    std::copy_n(next.data()+cell*count,count,Waves(segment,spectral)+active*count);
    auto* total=Waves(segment,false);
    auto* density=segment->GetDatum_ptr(W::WaveEnergyDensity);
    total[active]=view[2*cell];
    total[1-active]=0;
    density[active]=view[2*cell+1];
    density[1-active]=0;
    density[2]=total[active]>0 ? selected->frame.branch : 0;
  }
  selected->last=receipt;
  selected->observedEvents.swap(events);
  selected->observedWorkers.swap(workers);
  selected->observedWorkerAssignments.swap(workerAssignments);
  ++selected->completed;
  selected->batchCommitted=true;
  if (appliedMagneticJ) *appliedMagneticJ=static_cast<double>(receipt.magneticJ);
  return Status::Ok();
}

} } }
