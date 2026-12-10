#include "sep_b9_native_validation.h"
#include "sep_b6_native_validation.h"
#include "../coefficient_providers.h"
#include "../legacy_b9_exchange.h"
#include "../physics_checkpoint.h"
#include "../test/b9/legacy_exchange_oracle.h"
#include "../turbulence_production_adapter.h"
#include "sep_run_configuration.h"
#include "sep_background_runtime.h"
#include "sep_source_lifecycle.h"
#include "sep_transactional_output.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#ifdef _OPENMP
#include <omp.h>
#endif

void amps_time_step();

#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
namespace PIC::Mover::FieldLine {
bool SetDiagnosticStaticSegmentSchedule(bool enable);
}
#endif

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
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  bool previousSchedule = false;
  bool changedSchedule = false;
#endif
  ~Scope() {
    D::SelectB9Diagnostic(nullptr);
    PIC::BC::UserDefinedParticleInjectionFunction=injection;
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
    if (changedSchedule) PIC::Mover::FieldLine::SetDiagnosticStaticSegmentSchedule(previousSchedule);
#endif
  }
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
    for (const auto& assignment:diagnostic.observedWorkerAssignments)
      out<<"worker-particle "<<assignment.first<<' '<<assignment.second<<'\n';
  }
#if _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_ && _CUDA_MODE_ == _OFF_
  out<<"rng "<<RandomNumberGenerator::rndLastSeed<<' '<<RandomNumberGenerator::gen<<' '
     <<RandomNumberGenerator::dist<<' '<<RandomNumberGenerator::NormalSpareAvailable<<' '
     <<RandomNumberGenerator::NormalSpare<<'\n';
#endif
  out.close();
  return ids.empty()&&out.good();
}

// Score the B11 shell with independently decoded binary64 particle velocities
// and SI weights. The mesh pitch is retained only for the initialization
// quadrature and zero-flux interval audit. It is not an energy operand.
bool ObserveB11(std::ostream& out,int cut,const D::B9Diagnostic& diagnostic,
                const std::vector<long>& localParticles,double globalWeight) {
  for (long particle:localParticles) {
    std::uint64_t id=0;
    if (!A::ReadParticleIdentity(PB::GetParticleDataPointer(particle),&id).ok() ||
        id<90010 || id-90010>=diagnostic.particles.size()) return false;
    const auto& orbit=diagnostic.particles[id-90010];
    const auto index=orbit.pitchState;
    const auto& mesh=orbit.mesh;
    const bool resonant=(index>0 && mesh.linkBin[index-1]>=0) ||
                        (index<mesh.linkBin.size() && mesh.linkBin[index]>=0);
    out<<cut<<','<<id<<','<<PB::GetFieldLineCoord(particle)<<','
       <<PB::GetVParallel(particle)<<','<<PB::GetVNormal(particle)<<','
       <<globalWeight*PB::GetIndividualStatWeightCorrection(particle)<<','
       <<mesh.momentum<<','<<mesh.pitch[index]<<','<<resonant<<'\n';
  }
  return out.good();
}

// Read only committed orbit indices.  For a host-batched Markov process the
// conditional expected work uses the statistical count N_i=sum w_p at each
// accessible (p',mu_i), together with the beginning-of-batch wave spectrum.
// Passive gap particles have no link current. Their velocities and weights
// are still present in the normal initial/final per-particle CSV.
bool ObserveB9Counts(std::ostream& out,int cut,const D::B9Diagnostic& diagnostic,
                     const std::vector<long>& particles,double globalWeight) {
  std::map<std::pair<long double,long double>,long double> counts;
  for (long particle:particles) {
    std::uint64_t id=0;
    if (!A::ReadParticleIdentity(PB::GetParticleDataPointer(particle),&id).ok() ||
        id<90010 || id-90010>=diagnostic.particles.size()) return false;
    const auto& orbit=diagnostic.particles[id-90010];
    const auto i=orbit.pitchState;
    const auto& mesh=orbit.mesh;
    if ((i>0 && mesh.linkBin[i-1]>=0) || (i<mesh.linkBin.size() && mesh.linkBin[i]>=0))
      counts[{mesh.momentum,mesh.pitch[i]}]+=globalWeight*PB::GetIndividualStatWeightCorrection(particle);
  }
  for (const auto& entry:counts)
    out<<cut<<','<<entry.first.first<<','<<entry.first.second<<','<<entry.second<<'\n';
  return out.good();
}

// The committed cut is the entry state for the next frozen host batch.
// Depth is a dimensionless remaining optical depth. Preserve the pitch
// index and p' without decoding an edge from rounded Cartesian velocities.
bool ObserveB11Clocks(std::ostream& out,int cut,const D::B9Diagnostic& diagnostic,
                      const std::vector<long>& particles,double globalWeight,bool includeStream=false) {
  const auto snapshot=Background::SnapshotStore::Instance().Current();
  if (!snapshot || diagnostic.completed!=static_cast<std::uint64_t>(cut)) return false;
  for (long particle:particles) {
    std::uint64_t id=0;
    if (!A::ReadParticleIdentity(PB::GetParticleDataPointer(particle),&id).ok() ||
        id<90010 || id-90010>=diagnostic.particles.size()) return false;
    const auto& state=diagnostic.particles[id-90010];
    if (state.pitchState>=state.mesh.pitch.size()) return false;
    out<<cut<<','<<snapshot->field_line_generation()<<','<<state.segment<<','<<id<<','
       <<globalWeight*PB::GetIndividualStatWeightCorrection(particle)<<','
       <<state.mesh.momentum<<','<<state.pitchState<<','<<state.mesh.pitch[state.pitchState]<<','
       <<state.opticalDepth;
    if (includeStream) {
      // Directly read the committed Dmumu stream, including the initial
      // word. A direction error can be invisible in terminal occupancies.
      Transport::OperatorRandomState streams[3];
      std::memcpy(streams,PB::GetParticleDataPointer(particle)+Offset::OperatorRandomStates,sizeof streams);
      const auto& dm=streams[static_cast<int>(A::StochasticOperator::Dmumu)];
      out<<','<<dm.stream.keyIdentity<<','<<dm.stream.integerState<<','<<dm.acceptedIntervals;
    }
    out<<'\n';
  }
  // A rejected future host step can take the process through the fatal
  // runtime path. Flush the last committed readback before that attempt.
  out.flush();
  return out.good();
}

// Full-window diagnostics write dense, process-local cut records. Arrays
// contain native uint16 pitch indices and binary64 dimensionless depths
// in stable particle-ID order. The initial particle CSV supplies fixed
// momentum, weight and the node map. Write typed arrays separately so
// struct padding cannot enter the artifact. A generation and complete
// count guard each independently decodable cut, including before refusal.
bool ObserveB11ClockWindow(std::ostream& out,int cut,const D::B9Diagnostic& diagnostic,
                          const std::vector<long>& particles) {
  const auto snapshot=Background::SnapshotStore::Instance().Current();
  if (!snapshot || diagnostic.completed!=static_cast<std::uint64_t>(cut)) return false;
  const std::array<std::uint64_t,3> header{static_cast<std::uint64_t>(cut),
      snapshot->field_line_generation(),particles.size()};
  std::vector<std::uint16_t> states;
  std::vector<double> depths;
  states.reserve(particles.size());
  depths.reserve(particles.size());
  for (long particle:particles) {
    std::uint64_t id=0;
    if (!A::ReadParticleIdentity(PB::GetParticleDataPointer(particle),&id).ok() ||
        id!=90010+states.size() || states.size()>=diagnostic.particles.size()) return false;
    const auto& orbit=diagnostic.particles[states.size()];
    if (orbit.segment!=10 || orbit.pitchState>std::numeric_limits<std::uint16_t>::max() ||
        orbit.pitchState>=orbit.mesh.pitch.size() || !std::isfinite(orbit.opticalDepth) ||
        orbit.opticalDepth<0 || orbit.opticalDepth>std::numeric_limits<double>::max()) return false;
    states.push_back(static_cast<std::uint16_t>(orbit.pitchState));
    depths.push_back(static_cast<double>(orbit.opticalDepth));
  }
  out.write(reinterpret_cast<const char*>(header.data()),sizeof(header));
  out.write(reinterpret_cast<const char*>(states.data()),states.size()*sizeof(states.front()));
  out.write(reinterpret_cast<const char*>(depths.data()),depths.size()*sizeof(depths.front()));
  out.flush();
  return out.good();
}

std::ostream* b11Coefficients=nullptr;

void ObserveB11Jokipii(const A::ParticleContext& particle) {
  A::LocalBackground background;
  if (!A::EvaluateLocalBackground(particle,&background).ok()) {
    b11Coefficients->setstate(std::ios::failbit);
    return;
  }
  const auto& state=particle.state;
  const double speed=std::hypot(state.vParallelMPerS,state.vNormalMPerS);
  const double beta=speed/SpeedOfLight;
  const double momentum=state.massKg*speed/std::sqrt(1-beta*beta);
  const double mu=state.vParallelMPerS/speed;
  const A::PICPitchAngleDiffusionProvider provider(particle,background.identity);
  const auto sample=provider.Evaluate(0.0,momentum,mu);
  if (!sample.status.ok()) {
    b11Coefficients->setstate(std::ios::failbit);
    return;
  }
  *b11Coefficients<<particle.stableParticleId<<','<<speed<<','<<mu<<','
                  <<sample.dMuMuPerS<<','<<sample.dDmuMuDmuPerS<<'\n';
}

std::string CheckB11JokipiiPolicies(long id,double fieldT,double charge,C::Configuration nominal) {
  // Probe the actual FTE coefficient provider after the scored host steps.
  // Temporarily vary only its local magnetic-energy-density view (J/m³).
  // No particle motion or wave publication occurs during these queries.
  const auto snapshot=Background::SnapshotStore::Instance().Current();
  auto read=Background::SnapshotStore::Instance().BeginParticleRead(snapshot->epoch_seconds());
  A::ParticleContext particle;
  A::LocalBackground background;
  auto status=A::LoadParticle(id,&particle);
  // EvaluateLocalBackground uses the same time-plan admission as FTE.
  // Prepare a nominal interval for the read-only departure evaluations.
  double duration=0;
  if (status.ok()) status=A::PrepareParticleStep(&particle,0.5,&duration);
  if (status.ok()) status=A::EvaluateLocalBackground(particle,&background);
  if (!status.ok()) return status.message;
  auto* view=particle.segment->GetDatum_ptr(W::WaveEnergyDensity);
  struct Restore {
    C::Configuration config;
    double* view;
    double plus,minus;
    ~Restore() {view[0]=plus;view[1]=minus;C::SetActiveConfiguration(config);}
  } restore{nominal,view,view[0],view[1]};
  const double speed=2e6,pitch=0.7;
  const double beta=speed/SpeedOfLight;
  const double momentum=particle.state.massKg*speed/std::sqrt(1-beta*beta);
  const A::PICPitchAngleDiffusionProvider provider(particle,background.identity);
  const auto baseline=provider.Evaluate(0,momentum,pitch);
  const double total=view[0]+view[1];
  view[0]=total*0.25;
  view[1]=total*0.75;
  const auto split=provider.Evaluate(0,momentum,pitch);
  // An unpolarized slab law depends on the sum of both variances.
  // The signs of the pitch derivatives reverse for opposite pitches.
  const auto opposite=provider.Evaluate(0,momentum,-pitch);
  const bool splitPass=baseline.status.ok() && baseline.dMuMuPerS>0 && split.status.ok() && opposite.status.ok() &&
      std::abs(split.dMuMuPerS-baseline.dMuMuPerS)<=2e-13*baseline.dMuMuPerS &&
      std::abs(opposite.dDmuMuDmuPerS+split.dDmuMuDmuPerS)<=2e-13*baseline.dMuMuPerS;
  if (!splitPass) return "Jokipii split or pitch parity: "+baseline.status.message+"; "+split.status.message;
  const double ceiling=fieldT*fieldT/(2*VacuumPermeability);
  view[0]=ceiling/2;
  view[1]=ceiling*1.5;
  const auto rejected=provider.Evaluate(0,momentum,pitch);
  if (rejected.status.code!=Transport::StatusCode::InvalidCoefficient ||
      rejected.status.message.find("deltaB/B exceeds")==std::string::npos)
    return "Jokipii amplitude refusal: "+rejected.status.message;
  nominal.amplitudePolicy=C::TurbulenceAmplitudePolicy::LimitToMeanField;
  status=C::SetActiveConfiguration(nominal);
  if (!status.ok()) return status.message;
  const auto before=A::GetCoefficientProviderDiagnostics().amplitudeRegularizations;
  const auto limited=provider.Evaluate(0,momentum,pitch);
  const double predicted=baseline.dMuMuPerS*ceiling/total;
  const bool limitPass=limited.status.ok() && std::abs(limited.dMuMuPerS-predicted)<=2e-13*predicted &&
      A::GetCoefficientProviderDiagnostics().amplitudeRegularizations==before+1 &&
      view[0]==ceiling/2 && view[1]==ceiling*1.5;
  if (!limitPass) return "Jokipii amplitude limit or counter: "+limited.status.message;

  // The finite band must flag a nondifferentiable interior edge and
  // return zero outside. Allow the p-to-v conversion to differ by a
  // few ulps by placing the in-band query inside the edge equality envelope.
  view[0]=restore.plus;
  view[1]=restore.minus;
  const double k=std::abs(charge)*fieldT/(momentum*pitch);
  const double nominalUpper=nominal.spectrum.kMaxAtReferencePerM;
  nominal.spectrum.kMaxAtReferencePerM=k*(1+1e-10);
  status=C::SetActiveConfiguration(nominal);
  if (!status.ok()) return status.message;
  const auto upper=provider.Evaluate(0,momentum,pitch);
  const auto outside=provider.Evaluate(0,momentum,pitch*0.99);
  nominal.spectrum.kMaxAtReferencePerM=nominalUpper;
  nominal.spectrum.kMinAtReferencePerM=k*(1-1e-10);
  status=C::SetActiveConfiguration(nominal);
  if (!status.ok()) return status.message;
  const auto lower=provider.Evaluate(0,momentum,pitch);
  if (upper.status.code!=Transport::StatusCode::NondifferentiableCoefficient ||
      lower.status.code!=Transport::StatusCode::NondifferentiableCoefficient ||
      !outside.status.ok() || outside.dMuMuPerS!=0)
    return "Jokipii finite spectral edges: "+upper.status.message+"; "+lower.status.message+
        "; "+outside.status.message;
  return {};
}

// Read-only query of every four-marker occupancy. For each permitted
// direction deliver a single mark from the production Scatter function
// into private scratch at precisely t=1 s. Its returned bin debit is the
// operand actually used by the mover. No live owner, particle or RNG is
// accessed by the query. The scored host paths exercise the same calls.
class ReducedLinkDraw final : public Transport::RandomStream {
 public:
  explicit ReducedLinkDraw(bool right) : direction_(right ? 1.-1e-12 : 1e-12) {}
  double UniformOpen01() override { return direction_; }
  double Normal01() override { return std::numeric_limits<double>::quiet_NaN(); }
 private:
  const double direction_;
};

bool ExportReducedLinks(std::ostream& out,const D::B9Diagnostic& diagnostic,
                        const E::FrozenWaves& initial,double weight) {
  const auto& mesh=diagnostic.particles.front().mesh;
  const auto& frame=diagnostic.frame;
  const auto first=mesh.pitch.size()-4;
  const auto startingNode=diagnostic.particles.front().pitchState-first;
  const long double workSlope=weight*frame.gamma*frame.alfven*mesh.momentum;
  out<<std::setprecision(std::numeric_limits<long double>::max_digits10)
     <<"n0,n1,n2,n3,node,right,bin,rate_per_s,magnetic_j,owner_j,volume_m3\n";
  for (int a=0;a<=4;++a) for (int b=0;b<=4-a;++b) for (int c=0;c<=4-a-b;++c) {
    const int n[4]={a,b,c,4-a-b-c};
    auto waves=initial;
    std::array<long double,R::SpectralBins> change{};
    // Count particles above each link. Its change since t=0 equals the
    // signed net crossings. Each crossing exchanges -w gamma_A v_A p' dmu/2.
    for (int link=0;link<3;++link) {
      int crossed=startingNode>static_cast<unsigned>(link) ? -4 : 0;
      for (int j=link+1;j<4;++j) crossed+=n[j];
      const auto width=mesh.pitch[first+link+1]-mesh.pitch[first+link];
      change[waves.resolved ? mesh.linkBin[first+link] : 0]-=crossed*workSlope*width/2;
    }
    if (diagnostic.mode!=D::B9Mode::FrozenWaves)
      for (std::size_t j=0;j<change.size();++j) waves.magneticJ[j]+=change[j];
    std::vector<E::LinkRates> rates;
    if (!E::RateTable(frame,mesh,waves,&rates).ok()) return false;
    for (int j=0;j<4;++j) for (int side=0;side<2;++side) {
      const auto node=first+j;
      const auto& pair=rates[node];
      const long double rate=side ? pair.rightPerS : pair.leftPerS;
      int bin=-1;
      long double debit=0,owner=0;
      if (rate>0) {
        ReducedLinkDraw draw(side!=0);
        std::vector<E::ScatterEvent> event;
        const auto step=E::Scatter(frame,mesh,rates,node,weight,1,draw,
                                   pair.leftPerS+pair.rightPerS,&event);
        if (!step.status.ok() || step.events!=1 || event.size()!=1 ||
            step.state!=(side ? node+1 : node-1)) return false;
        bin=event.front().bin;
        if (bin<0 || bin>=static_cast<int>(change.size())) return false;
        for (std::size_t k=0;k<change.size();++k)
          if (static_cast<int>(k)!=bin && step.magneticChangeJ[k]!=0) return false;
        debit=step.magneticChangeJ[bin];
        owner=waves.magneticJ[waves.resolved ? bin : 0];
      }
      out<<a<<','<<b<<','<<c<<','<<n[3]<<','<<j<<','<<side<<','<<bin<<','
         <<rate<<','<<debit<<','<<owner<<','<<waves.volumeM3<<'\n';
    }
  }
  return out.good();
}

Result RunNative(bool checkpoint,bool benchmark=false) {
  Result result;
  const auto context=GetExecutionContext();
  if (context.inputPath.empty()) {
    result.status=Status::Skip;
    result.message=benchmark ? "B11N01 requires an explicit benchmark fixture" :
                               "B9N01 requires an explicit B9 native fixture";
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
  const bool ordinary=benchmark && mode=="jokipii";
  const bool feedback=mode=="feedback-growth" || mode=="feedback-damping" ||
      mode=="feedback-growth-frozen" || mode=="feedback-damping-frozen" ||
      (benchmark && (mode=="feedback-off" || mode=="feedback-null-frozen"));
  const bool gap=mode=="gap", edge=mode=="edge";
  const bool spectral=SW::IsActive();
  double hostDt=0;
  double sepDensity=250;
  int replicasPerNode=0;
  int hostSteps=0;
  std::uint64_t seedId=0;
  // B11 uses a separate request version. Its smoke uses the physical 1/m³
  // shell; the weekly sizing-only deck uses the inherited 250/m³ window.
  // B9's archived layouts, controls and keys keep their original parser.
  // Refinement requests keep the same stationary shell, normalization and
  // 2400 s observation window. At fixed density each node representative has
  // weight proportional to 1/N; at fixed N, dt changes only the duration of
  // each frozen-wave host batch. Restrict this schema to the declared runs.
  const bool refinement=benchmark && schema=="srcsep-b9-refinement-v1";
  const bool reseed=benchmark && schema=="srcsep-b11-reseed-v1" && mode=="feedback-growth";
  const bool depthReplay=benchmark && (schema=="srcsep-b11-depth-v1" || reseed) &&
      (mode=="feedback-growth" || mode=="feedback-growth-frozen" ||
       mode=="feedback-damping" || mode=="feedback-damping-frozen" ||
       mode=="feedback-null-frozen");
  // A two-interval prefix of the archived resolved-growth refinement. The
  // first interval sees identical seed waves in both arms. Only the second
  // can respond to the live bin update. Request the existing event observer
  // to decode signed link work without changing any stochastic keys.
  const bool binPrefix=benchmark && schema=="srcsep-b9-bin-prefix-v1" &&
      spectral && branch==1 && orientation==1 &&
      (mode=="feedback-growth" || mode=="feedback-growth-frozen");
  const bool clockWindow=benchmark && schema=="srcsep-b11-clock-window-v1" &&
      spectral && PIC::nTotalThreads==1 && branch==1 && orientation==1 && feedback &&
      (mode=="feedback-growth" || mode=="feedback-growth-frozen" ||
       mode=="feedback-damping" || mode=="feedback-damping-frozen");
  // The scored observer uses compact represented counts per p',mu
  // node at each committed cut. It selects the same single-branch host
  // exchange in either propagation sense and never advances its clocks.
  const bool qualification=benchmark && schema=="srcsep-b9-qualification-v1" &&
      (PIC::nTotalThreads==1 || PIC::nTotalThreads==2) && feedback && !ordinary &&
      (mode=="feedback-growth" || mode=="feedback-growth-frozen" ||
       mode=="feedback-damping" || mode=="feedback-damping-frozen");
  const bool binWindow=qualification ||
      (benchmark && (schema=="srcsep-b9-bin-window-v1" || clockWindow) &&
       branch==1 && orientation==1 && feedback && !ordinary &&
       (mode=="feedback-growth" || mode=="feedback-growth-frozen" ||
        mode=="feedback-damping" || mode=="feedback-damping-frozen"));
  // This schema admits only the owner-approved four-marker native slab. Its
  // fingerprint binds both wall depths, weights, SI inputs and key domains.
  // All material updates below still use the ordinary FTE-Dmumu time step.
  const bool reduced=benchmark && schema=="srcsep-b9-four-marker-v1" && orientation==1 &&
      (PIC::nTotalThreads==1 || PIC::nTotalThreads==2) &&
      (mode=="feedback-growth" || mode=="feedback-damping" ||
       mode=="feedback-growth-frozen" || mode=="feedback-damping-frozen");
  std::string reducedRole,fingerprint;
  const bool reducedRequest=reduced && bool(in>>reducedRole>>seedId>>fingerprint) && seedId>0 &&
      fingerprint=="fa9c2e21a391428fb4b546a61863f0793c41b6da5944bea60b8e17f38c1d356b" &&
      (reducedRole=="census" || reducedRole=="pilot" || reducedRole=="wall");
  if (reducedRequest) {
    hostDt=100;
    hostSteps=reducedRole=="wall" ? 1 : 24;
  }
  const bool feedbackInputs=reduced ? reducedRequest : benchmark ? (bool(in>>hostDt>>hostSteps>>replicasPerNode>>seedId>>sepDensity) &&
      seedId!=0 && (qualification ?
       ((hostDt==100 && hostSteps==2 && sepDensity==1 && replicasPerNode==1) ||
        ((hostDt==100 || hostDt==50 || hostDt==25) && hostDt*hostSteps==2400 &&
         (sepDensity==250 || sepDensity==600) &&
         (replicasPerNode==3 || replicasPerNode==12 || replicasPerNode==15 || replicasPerNode==30 ||
          replicasPerNode==60 || replicasPerNode==80 || replicasPerNode==120 || replicasPerNode==240)) ||
        // Half the 240-marker statistical weight on the same physical
        // deck. A two-batch prefix tests initialization and feedback
        // publication before committing to a full 2,400 s timing arm.
        (replicasPerNode==480 && spectral && hostDt==25 && sepDensity==600 &&
         (hostSteps==2 || hostDt*hostSteps==2400))) :
       (binPrefix || binWindow) ? (((hostDt==100 && hostSteps==(binPrefix ? 2 : 24)) ||
        // Refine only the wave publication cadence on the same 2,400 s shell.
        (binWindow && spectral && replicasPerNode==240 && (hostDt==50 || hostDt==25) && hostSteps*hostDt==2400)) &&
        ((spectral && sepDensity==600 && (replicasPerNode==12 || replicasPerNode==30 ||
                                          (binWindow && (replicasPerNode==60 || replicasPerNode==120 || replicasPerNode==240)))) ||
         (binWindow && !spectral && sepDensity==250 && (replicasPerNode==30 ||
                           replicasPerNode==60 || replicasPerNode==80)))) : refinement ?
       (!ordinary && (mode=="feedback-growth" || mode=="feedback-damping" ||
                      mode=="feedback-growth-frozen" || mode=="feedback-damping-frozen") &&
        (hostDt==100 || hostDt==50 || hostDt==25) && hostDt*hostSteps==2400 &&
        (sepDensity==250 || sepDensity==600) &&
        (replicasPerNode==3 || replicasPerNode==12 || replicasPerNode==30 ||
         replicasPerNode==60 || replicasPerNode==80)) :
       (replicasPerNode>0 && replicasPerNode<=60 &&
      ((ordinary && hostDt==0.5 && hostSteps==2 && sepDensity==1 && replicasPerNode==1) ||
       (feedback && hostDt==100 && ((hostSteps==2 && sepDensity==1) ||
                                    (hostSteps==24 && sepDensity==250))))))) :
      !feedback || (bool(in>>hostDt>>replicasPerNode>>seedId) &&
      (schema=="srcsep-b9-native-v1" || bool(in>>sepDensity)) &&
      (hostDt==100 || hostDt==50 || hostDt==25) && replicasPerNode>0 &&
      replicasPerNode<=32 && seedId!=0 && (sepDensity==250 || sepDensity==600));
  if (!All(header && feedbackInputs && !(in>>extra) &&
      (!clockWindow || (hostDt==25 && hostSteps==96 && replicasPerNode==240 && sepDensity==600)) &&
      (checkpoint ? schema=="srcsep-b10-native-v1" && !feedback &&
          (role=="continuous"||write||resume||refusal||hybrid) :
          benchmark ? (reduced || binPrefix || binWindow || refinement || depthReplay || schema=="srcsep-b11-native-v1") :
          schema=="srcsep-b9-native-v1" || (feedback && schema=="srcsep-b9-native-v2")) &&
      (branch==1 || branch==-1) &&
      (orientation==1 || orientation==-1) &&
      (mode=="growth" || mode=="damping" || mode=="coupled" || mode=="frozen" || mode=="off" ||
       (!checkpoint&&(mode=="peer-refusal" || mode=="two-branches")) ||
       gap || (edge && spectral) || feedback || ordinary || twoOwners || workerCells) &&
      FL::nFieldLine==1 && PIC::nTotalSpecies==1 && PB::GetAllPartNum()==0 &&
      A::PendingWaveContributionsEmpty())) {
    result.message="B9 requires an empty controlled analytic proton executable and a valid request";
    return result;
  }
  auto& line=FL::FieldLinesAll[0];
  constexpr int cells=16;
  constexpr int target=10;
  constexpr double fieldT=5e-9, numberDensity=4.792267349250855e6, volume=1e15;
  const double lengthM=(benchmark||feedback) ? 2e10 : 1e9;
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
  const double dt=(benchmark || feedback) ? hostDt : prescribed ? 0.5 : 100;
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
  diagnostic.observeEvents=reduced || (benchmark && !ordinary && hostSteps==2);
  diagnostic.mode=prescribed ? D::B9Mode::PrescribedTransfer :
      (mode=="off" || mode=="feedback-off") ? D::B9Mode::ExchangeOff :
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
  // At R=120, 240 and 480 this shell has 141,840, 283,680 and 567,360 markers in one cell.
  // Keep population merging inactive as in the lower-weight comparisons:
  // changing marker identity would invalidate the matched-key experiment.
  const int diagnosticPopulationLimit=(binWindow && replicasPerNode>=120) ? 200000*(replicasPerNode/120) : 100000;
  configuration.populationControl.minimumParticlesPerCell=0;
  configuration.populationControl.maximumParticlesPerCell=diagnosticPopulationLimit;
  configuration.mergeMinimum.value=0;
  configuration.mergeMaximum.value=diagnosticPopulationLimit;
  auto& wave=configuration.turbulence;
  wave.advectionEnabled=wave.reflectionEnabled=wave.cascadeEnabled=wave.shockInjectionEnabled=false;
  wave.coupling=Turbulence::CouplingPolicy::Disabled;
  auto& coefficient=configuration.coefficients;
  coefficient.source=C::SourceMode::SelfConsistent;
  coefficient.pitchAngle=ordinary ? C::PitchAngleKind::Jokipii1966 : C::PitchAngleKind::Constant;
  coefficient.constantDmumuPerS=0;
  coefficient.meanFreePath=C::MeanFreePathKind::FromSpatial;
  coefficient.amplitudePolicy=C::TurbulenceAmplitudePolicy::Reject;
  if (ordinary) {
    coefficient.spectrum.spectralIndex=5.0/3.0;
    coefficient.spectrum.kMinAtReferencePerM=2e-8;
    coefficient.spectrum.kMaxAtReferencePerM=8e-7;
    coefficient.spectrum.kMinRadialExponent=0;
    coefficient.spectrum.kMaxRadialExponent=0;
  }

  if (!All(Run::InstallActive(configuration).ok() && C::SetActiveConfiguration(coefficient).ok() &&
           Turbulence::SetActiveConfiguration(wave).ok())) return result;
  Mover::SelectProductionMover(Mover::ProductionMover::FocusedTransportDiffusion);
  AccountAdiabaticCoolingFlag=false;
  // Freeze the pilot seed before the native source layout binds campaign
  // identity. The two paired arms then initialize identical keyed streams.
  if (feedback || ordinary) A::CampaignRandomSeed=seedId;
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
          if (reseed) {
            // Keep the magnetic total fixed. The slab protons cannot
            // resonate in donor bin 15. Deposit its half-energy into
            // resonant bin 39 so only resolved local rates respond.
            const double transfer=bins[15]/2;
            bins[15]-=transfer;
            bins[39]+=transfer;
          }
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
  // Each stored binary64 weight is fixed before looking at native work.
  // Four complete traversals can withdraw at most half the seed of any
  // reachable owner. The statistical weight is in physical protons.
  const double globalWeight=reduced ? (spectral ? 767363832196370.125 : 17261285193975226.) :
      feedback ? sepDensity*volume : prescribed ? 1e11 : 1e12;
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
        // The ordinary kick starts well inside its own physical support.
        // Its plasma-frame momentum stays fixed while pitch changes.
        const long double p=gap ? 0 : ordinary ? 0.6L : 0.4L+0.5L*i/(smokeParticles-1);
        plan.pitchState=std::lower_bound(grid.begin(),grid.end(),p)-grid.begin();
      }
      pitch=grid[plan.pitchState];
    }
    const auto velocity=E::Encode(diagnostic.frame,momentum,pitch);
    seedParticle(std::move(plan),velocity,1);
  }
  if (reduced) {
    // p' fixes the resonance scale a=gamma_A qB/p'. Keep the full native
    // mesh, including the gap. The four connected positive nodes are its
    // final four entries. Both propagation signs use branch-frame pitch.
    const long double p=diagnostic.frame.gamma*background.protonChargeC*fieldT/6.2e-7L;
    E::PitchMesh mesh;
    if (!All(E::BuildPitchMesh(diagnostic.frame,p,1.0,&mesh).ok())) return result;
    const std::size_t first=mesh.pitch.size()-4;
    if (!All(mesh.pitch.size()>=5 && mesh.linkBin[first-1]<0 &&
             mesh.linkBin[first]==40 && mesh.linkBin[first+1]==39 && mesh.linkBin[first+2]==38)) {
      result.message="B9 reduced positive pitch links differ from the fixture";
      return result;
    }
    for (int i=0;i<4;++i) {
      D::B9Particle plan;
      plan.id=90010+i;
      plan.segment=target;
      plan.mesh=mesh;
      const bool upper=reducedRole=="wall" ? i>=2 : mode.find("growth")!=std::string::npos;
      plan.pitchState=first+(upper ? 3 : 0);
      // Independent SI wall hazards times 50 host seconds. Set only the
      // initial depth. The random direction and every later wait are native.
      if (reducedRole=="wall") plan.opticalDepth=upper ? 0.011693331656929661L : 0.04561571611403955L;
      const auto velocity=E::Encode(diagnostic.frame,p,mesh.pitch[plan.pitchState]);
      seedParticle(std::move(plan),velocity,1);
    }
  } else if (feedback) {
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
    const long double anisotropy=mode=="feedback-null-frozen" ? 0 :
        mode.find("damping")!=std::string::npos ? -0.2L : 0.2L;
    std::uint64_t id=90010;
    for (int i=0;i<speedCells;++i) {
      const long double c=SpeedOfLight;
      const long double v=2e6L+2e5L*(-1+2.0L*(i+0.5L)/speedCells);
      const long double p=mass*v/std::sqrt(1-(v/c)*(v/c));
      E::PitchMesh mesh;
      if (!All(E::BuildPitchMesh(diagnostic.frame,p,0.025,&mesh).ok())) return result;
      std::map<std::size_t,long double> passiveWidths;
      if (benchmark) {
        // Two Gauss nodes integrate (1+epsilon*mu)/a exactly on each
        // disconnected free-streaming interval. Both inserted links
        // remain nonresonant. The reachable wall keeps its original node.
        E::PitchMesh full;
        full.momentum=mesh.momentum;
        full.pitch.push_back(mesh.pitch.front());
        for (std::size_t j=0;j<mesh.linkBin.size();++j) {
          const auto lo=mesh.pitch[j], hi=mesh.pitch[j+1];
          if (mesh.linkBin[j]<0) {
            const auto half=(hi-lo)/2;
            for (const int sign:{-1,1}) {
              passiveWidths.emplace(full.pitch.size(),half);
              full.pitch.push_back((lo+hi)/2+sign*half/std::sqrt(3.0L));
              full.linkBin.push_back(-1);
            }
          }
          full.pitch.push_back(hi);
          full.linkBin.push_back(mesh.linkBin[j]);
        }
        mesh=std::move(full);
      }
      for (std::size_t j=0;j<mesh.pitch.size();++j) {
        const auto mu=mesh.pitch[j];
        const long double left=j>0 && mesh.linkBin[j-1]>=0 ? mu-mesh.pitch[j-1] : 0;
        const long double right=j+1<mesh.pitch.size() && mesh.linkBin[j]>=0 ? mesh.pitch[j+1]-mu : 0;
        const auto passive=passiveWidths.find(j);
        if (left+right==0 && passive==passiveWidths.end()) continue;
        const long double dualWidth=passive==passiveWidths.end() ? (left+right)/2 : passive->second;
        const long double jacobian=diagnostic.frame.gamma*(1+diagnostic.frame.alfven*v*mu/(c*c));
        const double correction=benchmark ?
            radial[i]/radialTotal*dualWidth*(1+anisotropy*mu)*jacobian/(2*replicasPerNode) :
            radial[i]/radialTotal*(left+right)*(1+anisotropy*mu)*jacobian/(4*replicasPerNode);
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
  diagnostic.observeWorkerAssignments=workerCells && role=="openmp";
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  // The fixture has occupied segments of both parities. Round-robin
  // ownership gives each of two real workers an input cohort under any
  // wait policy. Normal native stepping retains dynamic scheduling.
  if (workerCells) {
    scope.previousSchedule = PIC::Mover::FieldLine::SetDiagnosticStaticSegmentSchedule(true);
    scope.changedSchedule = true;
  }
#endif
  PIC::BC::UserDefinedParticleInjectionFunction=NoInjection;
  if (!All(D::SelectB9Diagnostic(ordinary?nullptr:&diagnostic).ok())) return result;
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
        if (workerCells) {
          // The transaction's owner inventory independently prohibits
          // duplicate or missing work. Check actual collected assignments
          // against static segment dispatch within each owning rank.
          pass=pass && diagnostic.observedWorkerAssignments.size()==localParticles.size();
          for (const auto& assignment:diagnostic.observedWorkerAssignments)
            pass=pass && assignment.second==
                diagnostic.particles.at(assignment.first-90010).segment%omp_get_max_threads();
        }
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
  const int steps=benchmark ? hostSteps : feedback ? static_cast<int>(2400/dt) : prescribed ? 1 : 2;
  long double holding=0, budget=0;
  std::uint64_t events=0;
  bool pass=true, ratesPass=true;
  long double maxRateRelativeError=0;
  std::ostringstream trace;
  trace<<std::setprecision(19)<<"interval,particle_change_total_j,wave_change_magnetic_j,holding_total_j,events,streaming_change_per_m2_s,first_particle_rate_per_s,reference_first_particle_rate_per_s\n";
  std::ostringstream binTrace;
  binTrace<<std::setprecision(19)<<"interval,bin,magnetic_j_before,magnetic_j_after";
  if (benchmark) binTrace<<",inactive_j_before,inactive_j_after";
  binTrace<<'\n';
  const auto initialRegularizations=A::GetCoefficientProviderDiagnostics().amplitudeRegularizations;
  std::ofstream countTrace, clockTrace, particleTrace, eventTrace, coefficientTrace;
  std::ofstream committedWork, committedWaves;
  std::streamoff committedWorkEnd=0, committedWavesEnd=0;
  std::string policyFailure;
  // U=0 in the stationary slab implies the zero Cartesian gradient tensor.
  // The ordinary mover queries this existing explicit diagnostic provider.
  std::optional<A::ScopedVelocityGradientFixture> velocityGradient;
  if (ordinary) velocityGradient.emplace(std::array<double,9>{});
  if (benchmark) {
    const auto suffix=std::to_string(PIC::ThisThread)+".csv";
    if (reduced && reducedRole=="pilot") {
      E::FrozenWaves seedWaves;
      seedWaves.resolved=spectral;
      seedWaves.volumeM3=FieldLine::FluxTubeGeometry::SegmentVolumeM3(segment,0);
      std::copy_n(Waves(segment,spectral)+active*stride,stride,seedWaves.magneticJ.begin());
      const auto table=context.artifactDirectory+"/b9-reduced-links-"+suffix;
      std::ofstream file(table);
      const bool exported=ExportReducedLinks(file,diagnostic,seedWaves,globalWeight);
      file.close();
      if (!All(exported && file.good())) {result.message="B9 reduced link export failed";return result;}
      result.artifacts.push_back(table);
    }
    if (qualification) {
      // The host can abort on a rejected owner debit. Persist only the
      // committed prefix, while the native owner reports the attempted
      // bin's old energy and signed debit on its refusal channel.
      committedWork.open(context.artifactDirectory+"/b9-work-prefix-"+suffix);
      committedWaves.open(context.artifactDirectory+"/b9-wave-prefix-"+suffix);
      if (!All(committedWork.good() && committedWaves.good())) return result;
    }
    if (depthReplay || clockWindow || reduced) {
      Background::PrepareSnapshotForParticleStep();
      const auto clockPath=context.artifactDirectory+
          (clockWindow ? "/b11-clock-window-v1.bin" : "/b11-clocks-"+suffix);
      clockTrace.open(clockPath,std::ios::binary);
      if (clockWindow) {
        clockTrace<<"srcsep-b11-clock-window-v1\n";
        if (!All(ObserveB11ClockWindow(clockTrace,0,diagnostic,localParticles))) return result;
      } else {
        clockTrace<<std::setprecision(std::numeric_limits<long double>::max_digits10)
                  <<"cut,generation,cell,id,weight,primed_momentum,pitch_index,pitch,depth";
        if (reduced) clockTrace<<",key_identity,rng_word,accepted_intervals";
        clockTrace<<'\n';
        if (!All(ObserveB11Clocks(clockTrace,0,diagnostic,localParticles,globalWeight,reduced))) return result;
      }
      result.artifacts.push_back(clockPath);
    }
    const auto path=context.artifactDirectory+"/b11-particles-"+std::to_string(PIC::ThisThread)+".csv";
    if (binWindow) {
      const auto countsPath=context.artifactDirectory+"/b9-counts-"+suffix;
      countTrace.open(countsPath);
      countTrace<<std::setprecision(std::numeric_limits<long double>::max_digits10)
                <<"cut,primed_momentum,pitch,physical_count\n";
      if (!All(ObserveB9Counts(countTrace,0,diagnostic,localParticles,globalWeight))) return result;
      result.artifacts.push_back(countsPath);
    }
    particleTrace.open(path);
    particleTrace<<std::setprecision(std::numeric_limits<long double>::max_digits10)
        <<"cut,id,line_coordinate,v_line_m_per_s,v_normal_m_per_s,weight,primed_momentum,pitch,resonant\n";
    if (!All(ObserveB11(particleTrace,0,diagnostic,localParticles,globalWeight))) return result;
    if (qualification) {
      particleTrace.flush();
      countTrace.flush();
      if (!All(particleTrace.good() && countTrace.good())) return result;
    }
    result.artifacts.push_back(path);
    if (diagnostic.observeEvents) {
      const auto eventsPath=context.artifactDirectory+"/b11-events-"+suffix;
      eventTrace.open(eventsPath);
      eventTrace<<std::setprecision(std::numeric_limits<long double>::max_digits10)
          <<"interval,id,mu_from,mu_to,reported_bin";
      if (reduced) eventTrace<<",elapsed_s,from_node,to_node,left_per_s,right_per_s,magnetic_j";
      eventTrace<<'\n';
      result.artifacts.push_back(eventsPath);
    }
    if (ordinary) {
      const auto coeffPath=context.artifactDirectory+"/b11-coefficients-"+suffix;
      coefficientTrace.open(coeffPath);
      coefficientTrace<<std::setprecision(std::numeric_limits<double>::max_digits10)
          <<"id,speed_m_per_s,pitch,diffusion_per_s,derivative_per_s\n";
      b11Coefficients=&coefficientTrace;
      if (!All(A::SetDiagnosticWaveObservers(ObserveB11Jokipii,nullptr,nullptr).ok())) return result;
      result.artifacts.push_back(coeffPath);
    }
  }
  const auto beforeHost=std::chrono::steady_clock::now();
  for (int step=0;step<steps;++step) {
    E::FrozenWaves snapshot;
    snapshot.resolved=spectral;
    snapshot.volumeM3=FieldLine::FluxTubeGeometry::SegmentVolumeM3(segment,0);
    std::copy_n(Waves(segment,spectral)+active*stride,stride,snapshot.magneticJ.begin());
    // Retain the unselected branch separately, including a bin that
    // appears only in that branch. The B11 scorer reads both owners
    // before and after every host interval in magnetic joules.
    std::array<double,R::SpectralBins> inactiveBefore{};
    if (benchmark) std::copy_n(Waves(segment,spectral)+(1-active)*stride,stride,inactiveBefore.begin());
    long double rate=0;
    if (!ordinary && (diagnostic.mode==D::B9Mode::Coupled || diagnostic.mode==D::B9Mode::FrozenWaves)) {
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
    const long double arithmetic=64*std::numeric_limits<double>::epsilon()*(kinetic+initialK);
    pass=pass && A::PendingWaveContributionsEmpty() &&
        (ordinary ? std::abs(kinetic-initialK)<=arithmetic && magnetic()==initialWave :
         receipt.particles==static_cast<std::uint64_t>(particles) &&
         std::abs(kinetic-initialK+2*(magnetic()-initialWave)-holding)<=budget);
    if (binWindow && !All(ObserveB9Counts(countTrace,step+1,diagnostic,localParticles,globalWeight))) return result;
    if ((depthReplay || reduced) && !All(ObserveB11Clocks(clockTrace,step+1,diagnostic,localParticles,globalWeight,reduced))) return result;
    if (clockWindow && !All(ObserveB11ClockWindow(clockTrace,step+1,diagnostic,localParticles))) return result;
    if (benchmark && (reduced || hostSteps<=2 || step==steps-1) &&
        !All(ObserveB11(particleTrace,step+1,diagnostic,localParticles,globalWeight))) return result;
    if (diagnostic.observeEvents) {
      for (const auto& event:diagnostic.observedEvents) {
        const auto& mesh=diagnostic.particles.at(event.particleId-90010).mesh;
        eventTrace<<step+1<<','<<event.particleId<<','<<mesh.pitch.at(event.link.from)<<','
                  <<mesh.pitch.at(event.link.to)<<','<<event.link.bin;
        if (reduced) eventTrace<<','<<event.link.elapsedS<<','<<event.link.from<<','<<event.link.to
            <<','<<event.link.leftPerS<<','<<event.link.rightPerS<<','<<event.link.magneticJ;
        eventTrace<<'\n';
      }
    }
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
    const auto* inactive=Waves(segment,spectral)+(1-active)*stride;
    for (int j=0;j<stride;++j) {
      if (prescribed && spectral && j!=bin) pass=pass && updated[j]==snapshot.magneticJ[j];
      if (gap) pass=pass && updated[j]==snapshot.magneticJ[j];
      pass=pass && updated[j]>=0 && inactive[j]==0;
      if (reduced || snapshot.magneticJ[j]!=0 || updated[j]!=0 ||
          (benchmark && (inactiveBefore[j]!=0 || inactive[j]!=0))) {
        binTrace<<step<<','<<(spectral ? j : -1)<<','<<snapshot.magneticJ[j]<<','<<updated[j];
        if (benchmark) binTrace<<','<<inactiveBefore[j]<<','<<inactive[j];
        binTrace<<'\n';
      }
    }
    if (qualification) {
      // Publish this interval only after the transaction returned and
      // the post-step state was observed. Preserve units and CSV fields
      // from the ordinary host ledger without recomputing the payment.
      committedWork<<trace.str().substr(static_cast<std::size_t>(committedWorkEnd));
      committedWaves<<binTrace.str().substr(static_cast<std::size_t>(committedWavesEnd));
      committedWorkEnd=trace.tellp();
      committedWavesEnd=binTrace.tellp();
      committedWork.flush();
      committedWaves.flush();
      countTrace.flush();
      if (!All(committedWork.good() && committedWaves.good() && countTrace.good())) return result;
    }
  }
  const long double particleChange=particleK()-initialK;
  const long double waveChange=magnetic()-initialWave;
  const long double streamingChange=streaming()-initialStreaming;
  if (prescribed) pass=pass && std::abs(particleChange+request)<=budget &&
      std::abs(2*waveChange-request)<=budget && events==1;
  else if (ordinary) {
    pass=pass && waveChange==0 && holding==0 &&
        std::abs(particleChange)<=128*std::numeric_limits<double>::epsilon()*initialK;
  } else if (diagnostic.mode==D::B9Mode::ExchangeOff || gap)
    pass=pass && particleChange==0 && waveChange==0 && holding==0 && events==0;
  // A finite key may have no jump or may return to the initial occupancy.
  // Each reduced key has an independent predicted path, including zero work.
  else if (reduced) pass=pass && (diagnostic.mode==D::B9Mode::FrozenWaves ? waveChange==0 : holding==0);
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
  if (benchmark) {
    const std::chrono::duration<double> hostElapsed=std::chrono::steady_clock::now()-beforeHost;
    if (binWindow) {
      countTrace.close();
      if (!All(countTrace.good())) return result;
    }
    if (depthReplay || clockWindow || reduced) {
      clockTrace.close();
      if (!All(clockTrace.good())) return result;
    }
    particleTrace.close();
    if (diagnostic.observeEvents) eventTrace.close();
    if (ordinary) {
      const auto cleared=A::SetDiagnosticWaveObservers(nullptr,nullptr,nullptr);
      b11Coefficients=nullptr;
      coefficientTrace.close();
      if (!All(cleared.ok()&&coefficientTrace.good())) return result;
    }
    if (!All(particleTrace.good()&&(!diagnostic.observeEvents||eventTrace.good()))) return result;
    result.metrics.push_back({"host_stepping_and_cut_io_s",hostElapsed.count(),0,"reported","s"});
    result.metrics.push_back({"segment_owner_rank",static_cast<double>(segment->Thread),0,"reported","rank"});
    result.metrics.push_back({"segment_volume_m3",
        FieldLine::FluxTubeGeometry::SegmentVolumeM3(segment,0),volume,"reported","m^3"});
    result.metrics.push_back({"alfven_speed_m_per_s",static_cast<double>(diagnostic.frame.alfven),0,"reported","m/s"});
    if (ordinary) {
      unsigned long long regularizations=A::GetCoefficientProviderDiagnostics().amplitudeRegularizations-
          initialRegularizations;
      MPI_Allreduce(MPI_IN_PLACE,&regularizations,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      result.metrics.push_back({"amplitude_regularizations",static_cast<double>(regularizations),0,"=","count"});
      pass=pass && regularizations==0;
      // Prepare the background collectively. Only the physical owner has
      // the native marker and its authoritative coefficient input.
      Background::PrepareSnapshotForParticleStep();
      if (!localParticles.empty()) policyFailure=CheckB11JokipiiPolicies(
          localParticles.front(),fieldT,background.protonChargeC,coefficient);
      const bool allPolicies=All(policyFailure.empty());
      result.metrics.push_back({"jokipii_policy_probe",allPolicies ? 1.0 : 0.0,1,"=","boolean"});
      pass=pass && allPolicies;
    }
  }
  result.metrics.push_back({"independent_rate_relative_error",static_cast<double>(maxRateRelativeError),
      static_cast<double>(B9Oracle::RateRelativeTolerance),"<=","1"});
  result.configuration={spectral ? "representation=wave-number-resolved" : "representation=integrated",
      "b9_mode="+mode};
  if (!policyFailure.empty()) result.configuration.push_back("policy_failure="+policyFailure);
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
  metadata.schemaVersion=benchmark ? "srcsep-b11-native-bins-v1" : "srcsep-b9-native-bins-v1";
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

Descriptor B11NativeDescriptor() {
  auto descriptor=B9NativeDescriptor();
  descriptor.id="B11N01";
  descriptor.name="Stationary legacy proton-shell benchmark";
  descriptor.description="Advance an isolated stationary proton cohort with the production FTE host.";
  descriptor.stateIsolation="fresh process and explicit B11 fixture";
  descriptor.callback=[] {return RunNative(false,true);};
  return descriptor;
}

} }
