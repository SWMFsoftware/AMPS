#include "sep_finite_wave_validation.h"

#include "sep_finite_wave_harness.h"
#include "sep_finite_wave_reference.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace SEP { namespace Testing {
namespace {
namespace FWE = Validation::FiniteWaveEnergy;
using Transport::KeyedRandomStream;
using Transport::KeyedRandomStreamState;

constexpr long double MaximumMagneticEnergyJ=1.0L;
constexpr long double DiffusionScaleJPerS=1.0L;
constexpr std::size_t Intervals[]={64,128,256};
constexpr std::size_t PathCount=65536;
constexpr long double Accuracy=1e-12L;
constexpr long double StandardErrors=6.0L;
constexpr std::uint64_t StoppedOperator=UINT64_C(0x46574553544f50); // "FWESTOP"
constexpr std::uint64_t SamplingPurpose=UINT64_C(0x46574530314d43); // "FWE01MC"

Result TestResult() {
  Result result;
  result.status=Status::Pass;
  result.configuration={"evidence=stopped-mathematical-verification",
    "time=plasma-frame seconds","wave_storage=magnetic energy [J]"};
  return result;
}

// The callback's status and the serialized numeric gate are derived from the
// same comparison. NaN/overflow is a failed check, never an implicit pass.
void UpperBound(Result& result, const std::string& name,
                long double value, long double limit, const char* units) {
  result.metrics.push_back({name,static_cast<double>(value),
    static_cast<double>(limit),"<=",units});
  if (!std::isfinite(value) || value>limit) result.status=Status::Fail;
}

void LowerBound(Result& result, const std::string& name,
                long double value, long double limit, const char* units) {
  result.metrics.push_back({name,static_cast<double>(value),
    static_cast<double>(limit),">=",units});
  if (!std::isfinite(value) || value<limit) result.status=Status::Fail;
}

void Report(Result& result, const std::string& name, long double value,
            const char* units) {
  result.metrics.push_back({name,static_cast<double>(value),0.0,"",units});
}

long double RelativeError(long double actual, long double expected) {
  return std::fabs(actual-expected)/std::fabs(expected);
}

void RequireOK(const Transport::Status& status, const char* operation) {
  if (!status.ok()) throw std::runtime_error(std::string(operation)+": "+status.message);
}

std::ostringstream CsvStream() {
  std::ostringstream output;
  output.imbue(std::locale::classic());
  output << std::setprecision(std::numeric_limits<long double>::max_digits10);
  return output;
}

std::string ExactText(long double value) {
  auto output=CsvStream();
  output << value;
  return output.str();
}

void CommitCsv(Result& result, const std::string& fileName,
               const std::ostringstream& csv) {
  // The native registry assigns a distinct directory to every rank and
  // replicate. The source runner supplies one directory per compiler mode.
  // Publication occurs only after the entire file has flushed successfully.
  const auto& directory=GetExecutionContext().artifactDirectory;
  if (directory.empty()) throw std::runtime_error("FWE artifact directory was not provided");
  const std::string target=directory+"/"+fileName;
  const std::string temporary=target+".tmp";
  std::ofstream output(temporary);
  output << csv.str();
  output.close();
  if (output.fail() || std::rename(temporary.c_str(),target.c_str())!=0)
    throw std::runtime_error("could not publish FWE table "+target);
  result.artifacts.push_back(target);
}

FWE::StoppedChain NormalFormChain(std::size_t intervals, long double driftJPerS) {
  FWE::StoppedChain chain;
  RequireOK(FWE::BuildUniformChain(0.0L,MaximumMagneticEnergyJ,intervals,
      [driftJPerS](long double waveJ) {
        // The square-root diffusion has D=q W in J^2/s. The physical
        // stimulated generator uses b=0. FWE02 deliberately supplies b=q.
        return FWE::GeneratorCoefficients{DiffusionScaleJPerS*waveJ,driftJPerS};
      },&chain),"build normal-form stopped chain");
  return chain;
}

bool SameStream(const KeyedRandomStreamState& a, const KeyedRandomStreamState& b) {
  return a.schema==b.schema && a.keyIdentity==b.keyIdentity &&
    a.integerState==b.integerState && a.hasSpareNormal==b.hasSpareNormal &&
    a.spareNormal==b.spareNormal;
}

bool RoundoffEqual(long double a, long double b) {
  const long double scale=std::max(std::fabs(a),std::fabs(b));
  return std::fabs(a-b)<=64*std::numeric_limits<long double>::epsilon()*scale;
}

bool CheckStoppedClock(const FWE::StoppedChain& chain, std::uint64_t seed) {
  const std::size_t initialNode=Intervals[0]/4;
  const long double rate=chain.rates[initialNode].minusPerS+chain.rates[initialNode].plusPerS;
  const long double full=std::numeric_limits<long double>::infinity();
  KeyedRandomStream reference(seed,0,StoppedOperator,0);
  KeyedRandomStream stream(seed,0,StoppedOperator,0);
  FWE::StoppedState state;
  state.node=initialNode;

  // Frozen rates give tau=-ln(U) and t_event=tau/(q_plus+q_minus). Cut an
  // event's elapsed time in half, then prove that only the depth draw occurred.
  // A premature choice of target would advance the independent keyed stream.
  const long double depth=-std::log(static_cast<long double>(reference.UniformOpen01()));
  const long double halfTime=depth/(2*rate);
  const auto first=FWE::AdvanceStopped(chain,halfTime,&state,&stream);
  if (!first.status.ok() || first.jumped || first.elapsedS!=halfTime ||
      state.node!=initialNode || !state.armed || !RoundoffEqual(state.opticalDepth,depth/2) ||
      !SameStream(stream.SaveState(),reference.SaveState())) return false;

  // Persist the clock and stream together. The next uniform draw selects
  // the sign only at event time, and the third draw arms the interior target.
  FWE::StoppedState resumed=state;
  KeyedRandomStream reloaded(seed,0,StoppedOperator,0);
  if (!reloaded.RestoreState(stream.SaveState()).ok()) return false;
  const std::size_t selected=reference.UniformOpen01()<0.5 ? initialNode+1 : initialNode-1;
  const long double nextDepth=-std::log(static_cast<long double>(reference.UniformOpen01()));
  const auto second=FWE::AdvanceStopped(chain,full,&resumed,&reloaded);
  if (!second.status.ok() || !second.jumped || !RoundoffEqual(second.elapsedS,halfTime) ||
      resumed.node!=selected || !resumed.armed || !RoundoffEqual(resumed.opticalDepth,nextDepth) ||
      !SameStream(reloaded.SaveState(),reference.SaveState())) return false;

  // A stopped endpoint has no hazard, a zero elapsed interval, and no new
  // mark or depth draw. Check both the zero-energy node and the upper stop.
  const auto saved=reloaded.SaveState();
  for (const std::size_t endpoint : {std::size_t(0),chain.nodes.size()-1}) {
    FWE::StoppedState endpointState;
    endpointState.node=endpoint;
    const auto halted=FWE::AdvanceStopped(chain,full,&endpointState,&reloaded);
    if (!halted.status.ok() || halted.jumped || halted.elapsedS!=0 ||
        endpointState.node!=endpoint || endpointState.armed ||
        !SameStream(saved,reloaded.SaveState())) return false;
  }
  return true;
}

std::size_t UnresolvedStoppedFlightFailures(std::uint64_t seed) {
  FWE::StoppedChain chain;
  chain.nodes={0,1,2};
  chain.rates.resize(chain.nodes.size());
  const long double tinyMark=std::ldexp(1.0L,-60);
  constexpr long double full=std::numeric_limits<long double>::infinity();
  // Either positive mark can be lost on the binary64 keyed grid. Also
  // test a finite cut with Q dt below an ulp of the armed unit residual.
  // Work below the target's long-double precision on every platform.
  // All three failures must leave the clock and RNG unchanged.
  const long double tinyCut=std::ldexp(1.0L,-std::numeric_limits<long double>::digits-8);
  std::size_t failures=0;
  for (const auto scenario : {0,1,2}) {
    chain.rates[1].minusPerS=scenario==0?tinyMark:1;
    chain.rates[1].plusPerS=scenario==1?tinyMark:1;
    const bool finiteCut=scenario==2;
    FWE::StoppedState state;
    state.node=1;
    state.armed=finiteCut;
    state.opticalDepth=finiteCut?1:0;
    KeyedRandomStream stream(seed,0,StoppedOperator,0);
    const auto before=stream.SaveState();
    const auto step=FWE::AdvanceStopped(chain,finiteCut?tinyCut:full,&state,&stream);
    failures+=step.status.code!=Transport::StatusCode::UnresolvedCoefficient || step.jumped ||
        step.elapsedS!=0 || state.node!=1 || state.armed!=finiteCut ||
        state.opticalDepth!=(finiteCut?1:0) || !SameStream(before,stream.SaveState());
  }
  return failures;
}

} // namespace

FiniteWaveFixture::StoppedSample FiniteWaveFixture::SampleStoppedChain(
    const FWE::StoppedChain& chain, std::size_t initialNode, std::size_t pathCount,
    std::uint64_t seed, std::uint64_t operatorId) {
  StoppedSample sample;
  if (chain.nodes.size()<3 || initialNode==0 || initialNode>=chain.nodes.size()-1)
    throw std::runtime_error("stopped sample requires an interior initial node");
  // Each path uses only its logical index as the keyed particle ID. The
  // stopped time accumulates in seconds. The work guard diagnoses a
  // non-exiting regression rather than accepting or restarting a path.
  const auto intervals=chain.nodes.size()-1;
  if (intervals>std::numeric_limits<std::size_t>::max()/128/intervals)
    throw std::runtime_error("stopped sample work guard is outside size range");
  const std::size_t maxEvents=128*intervals*intervals;
  const long double full=std::numeric_limits<long double>::infinity();
  for (std::size_t path=0;path<pathCount;++path) {
    KeyedRandomStream stream(seed,path,operatorId,0);
    FWE::StoppedState state;
    state.node=initialNode;
    long double timeS=0;
    std::size_t draws=0;
    bool valid=true;
    while (state.node>0 && state.node<chain.nodes.size()-1 && draws<maxEvents) {
      const auto advance=FWE::AdvanceStopped(chain,full,&state,&stream);
      if (!advance.status.ok() || !advance.jumped || !(advance.elapsedS>0)) {
        valid=false;
        break;
      }
      timeS+=advance.elapsedS;
      ++draws;
    }
    if (!valid || (state.node!=0 && state.node!=chain.nodes.size()-1) || !std::isfinite(timeS)) {
      ++sample.invalidPaths;
      continue;
    }
    if (state.node==0) ++sample.lowerHits;
    ++sample.completed;
    // Welford's centered sum avoids cancellation when estimating the sample
    // standard error sqrt(sum((t_i-mean)^2)/(n(n-1))) in seconds.
    const long double delta=timeS-sample.meanExitTimeS;
    sample.meanExitTimeS+=delta/sample.completed;
    sample.timeSumSquaresS2+=delta*(timeS-sample.meanExitTimeS);
  }
  return sample;
}

namespace {
Result NormalFormBenchmark() {
  Result result=TestResult();
  result.message="absorbing generator, independent discrete and continuum exit-time references";
  result.hasSeed=true;
  result.seed=TestSeed(20606,SamplingPurpose);
  result.configuration.insert(result.configuration.end(),{
    "W0_J=0.25","M_J=1","q_J_per_s=1","meshes=64,128,256",
    "monte_carlo_mesh=64","paths=65536","stochastic_gate_standard_errors=6"});

  auto csv=CsvStream();
  csv << "intervals,W0_J,P0_discrete,P0_MC,P0_se,P0_exact,P0_error,"
         "T_discrete_s,T_MC_s,T_MC_se_s,T_harmonic_s,T_exact_s,T_error_s\n";
  long double timeError[3]={0,0,0};
  for (std::size_t mesh=0;mesh<3;++mesh) {
    const std::size_t n=Intervals[mesh], i=n/4;
    const std::string suffix="_N"+std::to_string(n);
    const auto chain=NormalFormChain(n,0.0L);
    FWE::StoppedSolution solution;
    FWE::NormalFormReference reference;
    RequireOK(FWE::SolveStopped(chain,&solution),"solve discrete stopped equations");
    if (!FWE::EvaluateNormalForm(MaximumMagneticEnergyJ,DiffusionScaleJPerS,i,n,&reference))
      throw std::runtime_error("normal-form independent reference is unresolved");
    const auto probability=solution.lowerHitProbability.at(i);
    const auto timeS=solution.meanExitTimeS.at(i);
    timeError[mesh]=std::fabs(timeS-reference.meanExitTimeS);
    UpperBound(result,"lower_hit_relative_error"+suffix,
        RelativeError(probability,reference.lowerHitProbability),Accuracy,"1");
    UpperBound(result,"discrete_time_relative_error"+suffix,
        RelativeError(timeS,reference.discreteMeanExitTimeS),Accuracy,"1");
    Report(result,"continuum_time_absolute_error"+suffix,timeError[mesh],"s");

    csv << n << ",0.25," << probability << ',';
    if (mesh==0) {
      UpperBound(result,"clock_and_absorbing_state_failures",
          CheckStoppedClock(chain,result.seed)?0:1,0,"count");
      UpperBound(result,"unresolved_stopped_flights_accepted_or_mutated",
          UnresolvedStoppedFlightFailures(result.seed),0,"count");
      const auto sample=FiniteWaveFixture::SampleStoppedChain(chain,i,PathCount,
          result.seed,StoppedOperator);
      UpperBound(result,"incomplete_or_out_of_domain_paths",
          PathCount-sample.completed,0,"count");
      Report(result,"invalid_paths",sample.invalidPaths,"count");
      if (sample.completed<2) throw std::runtime_error("too few stopped paths for Monte Carlo uncertainty");
      const long double measured=static_cast<long double>(sample.lowerHits)/sample.completed;
      // Sampling is compared against the exact discrete generator, whose
      // Bernoulli variance is p(1-p). Continuum error is measured separately.
      const long double probabilitySE=std::sqrt(probability*(1-probability)/sample.completed);
      const long double timeSE=std::sqrt(sample.timeSumSquaresS2/
          (static_cast<long double>(sample.completed)*(sample.completed-1)));
      UpperBound(result,"monte_carlo_lower_hit_standard_errors",
          std::fabs(measured-probability)/probabilitySE,StandardErrors,"standard error");
      UpperBound(result,"monte_carlo_exit_time_standard_errors",
          std::fabs(sample.meanExitTimeS-timeS)/timeSE,StandardErrors,"standard error");
      Report(result,"monte_carlo_lower_hit_probability",measured,"1");
      Report(result,"monte_carlo_mean_exit_time",sample.meanExitTimeS,"s");
      csv << measured << ',' << probabilitySE << ',' << reference.lowerHitProbability
          << ',' << std::fabs(probability-reference.lowerHitProbability) << ','
          << timeS << ',' << sample.meanExitTimeS << ',' << timeSE;
    } else {
      csv << ",," << reference.lowerHitProbability << ','
          << std::fabs(probability-reference.lowerHitProbability) << ',' << timeS << ",,";
    }
    csv << ',' << reference.discreteMeanExitTimeS << ',' << reference.meanExitTimeS
        << ',' << timeError[mesh] << '\n';
  }

  // The frozen bands are from the harmonic tail and an analytic trapezoid
  // remainder bound, not from the numerical solution or chosen keys.
  const long double minimumOrder[]={0.9873L,0.9944L};
  const long double maximumOrder[]={0.9937L,0.9961L};
  for (std::size_t k=0;k<2;++k) {
    const auto estimate=EstimateRefinementOrder(static_cast<double>(timeError[k]),
        static_cast<double>(timeError[k+1]),
        static_cast<double>(MaximumMagneticEnergyJ/Intervals[k]),
        static_cast<double>(MaximumMagneticEnergyJ/Intervals[k+1]));
    const std::string pair=std::to_string(Intervals[k])+"_to_"+std::to_string(Intervals[k+1]);
    const long double order=estimate.valid?estimate.observedOrder:
        std::numeric_limits<long double>::quiet_NaN();
    LowerBound(result,"exit_time_order_min_"+pair,order,minimumOrder[k],"1");
    UpperBound(result,"exit_time_order_max_"+pair,order,maximumOrder[k],"1");
    UpperBound(result,"nondecreasing_exit_time_error_"+pair,timeError[k+1]>=timeError[k]?1:0,0,"count");
  }
  UpperBound(result,"finest_continuum_time_absolute_error",timeError[2],1.461e-3L,"s");
  CommitCsv(result,"FWE01-normal-form.csv",csv);
  return result;
}

long double WrongDriftLowerHit(std::size_t node, std::size_t intervals) {
  // At W_i=i h, q_minus/q_plus=(2i-1)/(2i+1). Successive differences
  // of the upper-hit solution are proportional to 1/(2i-1), independent
  // of the tridiagonal solver. Lower-hit is its complement.
  long double sum=0, initial=0;
  for (std::size_t k=1;k<=intervals;++k) {
    sum+=1.0L/(2*k-1);
    if (k==node) initial=sum;
  }
  return 1.0L-initial/sum;
}

long double EnergyIdentityResidual(const FWE::StoppedChain& chain) {
  long double maximum=0;
  for (std::size_t i=1;i+1<chain.nodes.size();++i) {
    for (const auto adjacent : {i-1,i+1}) {
      // This deliberately valid represented-particle energy ledger uses
      // K(W)=2(M-W) [J] and E_wave=2W [J]. Every possible jump conserves
      // K+2W even when it is sampled from the incorrect moment generator.
      const long double before=chain.nodes[i], after=chain.nodes[adjacent];
      const long double deltaK=2*(MaximumMagneticEnergyJ-after)-
          2*(MaximumMagneticEnergyJ-before);
      maximum=std::max(maximum,std::fabs(deltaK+2*(after-before)));
    }
  }
  return maximum;
}

Result WrongDriftControl() {
  Result result=TestResult();
  result.message="wrong total derivative fails hit-probability gates while conserving energy";
  result.configuration.insert(result.configuration.end(),{
    "W0_J=0.25","M_J=1","D=qW","b=q=1 J/s","meshes=64,128,256"});
  auto csv=CsvStream();
  csv << "intervals,W0_J,P0_discrete,P0_wrong_drift_exact,P0_correct,"
         "P0_correct_relative_error,T_discrete_s,maximum_energy_residual_J\n";
  long double previousError=0;
  for (const auto n : Intervals) {
    const auto chain=NormalFormChain(n,DiffusionScaleJPerS);
    FWE::StoppedSolution solution;
    RequireOK(FWE::SolveStopped(chain,&solution),"solve wrong-drift stopped equations");
    const std::string suffix="_N"+std::to_string(n);
    const long double p0=solution.lowerHitProbability.at(n/4);
    const long double wrong=WrongDriftLowerHit(n/4,n);
    const long double error=RelativeError(p0,0.75L);
    UpperBound(result,"wrong_drift_discrete_reference_error"+suffix,
        RelativeError(p0,wrong),Accuracy,"1");
    UpperBound(result,"wrong_generator_accepted_by_correct_gate"+suffix,
        error<=Accuracy?1:0,0,"count");
    UpperBound(result,"wrong_generator_did_not_move_away"+suffix,
        error<=previousError?1:0,0,"count");
    Report(result,"wrong_drift_lower_hit_probability"+suffix,p0,"1");
    const long double residualJ=EnergyIdentityResidual(chain);
    UpperBound(result,"wrong_drift_energy_identity_residual"+suffix,residualJ,0,"J");
    // The endpoint is stopped. Recover the W -> 0 interior drift from
    // b(W_i)=h(q_plus-q_minus) at the first two nodes, extrapolating the
    // affine form b(0)=2b(h)-b(2h). The wrong generator prescribes b=q.
    const long double h=chain.nodes[1]-chain.nodes[0];
    const auto& first=chain.rates[1];
    const auto& second=chain.rates[2];
    const long double zeroDrift=h*(2*(first.plusPerS-first.minusPerS)-
                                   (second.plusPerS-second.minusPerS));
    UpperBound(result,"wrong_zero_state_drift_relative_error"+suffix,
        RelativeError(zeroDrift,DiffusionScaleJPerS),Accuracy,"1");
    Report(result,"wrong_continuum_zero_state_drift"+suffix,zeroDrift,"J/s");
    previousError=error;
    csv << n << ",0.25," << p0 << ',' << wrong << ",0.75," << error << ','
        << solution.meanExitTimeS.at(n/4) << ',' << residualJ << '\n';
  }
  CommitCsv(result,"FWE02-wrong-drift.csv",csv);
  return result;
}

} // namespace

FiniteWaveFixture::ApprovedProtonOrbit FiniteWaveFixture::ApprovedOneBinSource() {
  // These are the controlled RC/FCT fixture inputs pinned in the plan.
  // Compute the wave-frame orbit from SI constants independently of RC.
  // The Lorentz transform uses p'_parallel=Gamma(p_parallel-u E/c^2)
  // and preserves p_perp. The stopped process starts at the declared wave
  // pitch 1/2 on that fixed p' orbit, not at the fixture's source pitch.
  const long double massKg=1.67262192369e-27L;
  const long double lightMPerS=299792458.0L;
  const long double sourceSpeedMPerS=2e7L, sourcePitch=0.4L;
  const long double waveSpeedMPerS=4e5L;
  const long double beta=sourceSpeedMPerS/lightMPerS;
  const long double gamma=1/std::sqrt((1-beta)*(1+beta));
  const long double betaWave=waveSpeedMPerS/lightMPerS;
  const long double gammaWave=1/std::sqrt((1-betaWave)*(1+betaWave));
  // E/c^2=gamma*m and p=gamma*m*v in the plasma-frame source.
  const long double momentum=gamma*massKg*sourceSpeedMPerS;
  const long double waveParallel=gammaWave*(momentum*sourcePitch-waveSpeedMPerS*gamma*massKg);
  const long double wavePerpendicular=momentum*std::sqrt((1-sourcePitch)*(1+sourcePitch));
  const FWE::OneBinInput reference{massKg,1.602176634e-19L,1.256637062e-6L,
      5e-9L,1e6L,waveSpeedMPerS,std::hypot(waveParallel,wavePerpendicular),1e6L};
  return {reference,momentum*sourcePitch,wavePerpendicular};
}

namespace {
Result OneBinReferences() {
  Result result=TestResult();
  result.message="independent one-bin scale, exit time, and accessible depletion endpoint";
  const auto input=FiniteWaveFixture::ApprovedOneBinFixture();
  result.configuration.insert(result.configuration.end(),{
    "fixture=approved-RC-FCT-proton-orbit","branch=along-B","helicity=right",
    "pitch_frame=wave-frame","stopped_pitch=0.25,0.5,0.75",
    "mass_kg=1.67262192369e-27","charge_C=1.602176634e-19",
    "mu0_H_per_m=1.256637062e-6","B_T=5e-9","volume_m3=1e6",
    "c_m_per_s=299792458","p_source_speed_m_per_s=2e7","p_source_pitch=0.4",
    "wave_speed_m_per_s=4e5","statistical_weight=1e6",
    "wave_momentum_kg_m_per_s="+ExactText(input.waveMomentumKgMPerS)});
  FWE::OneBinReference reference;
  if (!FWE::EvaluateOneBin(input,&reference))
    throw std::runtime_error("independent one-bin quadrature did not resolve the declared fixture");
  result.configuration.push_back("k_edges_per_m="+ExactText(reference.kStarPerM)+","+
      ExactText(8*reference.kStarPerM));
  Report(result,"initial_magnetic_wave_energy",
      reference.constraintJ*(FWE::OneBinUpperPitch-FWE::OneBinInitialPitch),"J");

  auto csv=CsvStream();
  csv << "wave_pitch,anchored_scale_m_per_kg,integrated_scale_m_per_kg,scale_relative_error\n";
  long double maxScaleError=0;
  UpperBound(result,"scale_check_points_missing",
      reference.pitch.size()==FWE::OneBinScalePoints?0:1,0,"count");
  for (std::size_t i=0;i<reference.pitch.size();++i) {
    const long double closed=reference.scale.at(i), integrated=reference.integratedScale.at(i);
    // The anchor s(l)=0 is exact. Relative metrics only exist for the
    // positive differences s(zeta)-s(l) [m/kg], for which s'=1/(J d).
    const long double error=i==0 ? 0 : RelativeError(integrated,closed);
    if (i==0) UpperBound(result,"scale_anchor_absolute_error",
        std::max(std::fabs(closed),std::fabs(integrated)),0,"m/kg");
    else if (!std::isfinite(error)) maxScaleError=error;
    else if (std::isfinite(maxScaleError)) maxScaleError=std::max(maxScaleError,error);
    csv << reference.pitch[i] << ',' << closed << ',' << integrated << ',' << error << '\n';
  }
  UpperBound(result,"maximum_scale_relative_error",maxScaleError,1e-13L,"1");
  const long double exactP=std::log(5.0L/4)/std::log(15.0L/7);
  UpperBound(result,"upper_hit_probability_relative_error",
      RelativeError(reference.upperHitProbability,exactP),1e-14L,"1");
  Report(result,"upper_hit_probability",reference.upperHitProbability,"1");

  // Both independent rules solve the finite Green integral
  // T=int_l^r G(x,y) J(y)/W(y) dy in plasma-frame seconds. Their
  // difference must satisfy the frozen relative tolerance and both
  // individual absolute quadrature error estimates.
  const auto& gk=reference.gaussKronrod;
  const auto& ts=reference.tanhSinh;
  const long double differenceS=std::fabs(gk.value-ts.value);
  UpperBound(result,"quadrature_nonconvergence_count",
      (gk.converged?0:1)+(ts.converged?0:1),0,"count");
  UpperBound(result,"invalid_exit_times",gk.value>0&&ts.value>0?0:1,0,"count");
  UpperBound(result,"exit_time_quadrature_relative_difference",
      RelativeError(ts.value,gk.value),1e-12L,"1");
  UpperBound(result,"exit_time_difference_gk_estimate",differenceS,gk.absoluteError,"s");
  UpperBound(result,"exit_time_difference_ts_estimate",differenceS,ts.absoluteError,"s");
  // The independently integrated backward ODE fixes the absolute seconds
  // scale. The two Green rules share W=a(r-zeta) and would agree even if
  // that constraint were scaled incorrectly. Reproduce this fixture with
  // validation/physics/recompute_fwe03_exit_time.py.
  constexpr long double BackwardOdeExitTimeS=1745.403390544173638879546124128338868024L;
  UpperBound(result,"exit_time_gauss_kronrod_backward_ode_relative_error",
      RelativeError(gk.value,BackwardOdeExitTimeS),Accuracy,"1");
  UpperBound(result,"exit_time_tanh_sinh_backward_ode_relative_error",
      RelativeError(ts.value,BackwardOdeExitTimeS),Accuracy,"1");
  Report(result,"exit_time_backward_ode_reference",BackwardOdeExitTimeS,"s");
  Report(result,"exit_time_gauss_kronrod",gk.value,"s");
  Report(result,"exit_time_tanh_sinh",ts.value,"s");

  auto endpoint=CsvStream();
  endpoint << "distance_to_depletion_pitch,endpoint_relative_error,endpoint_relative_bound\n";
  UpperBound(result,"invalid_endpoint_limit",
      std::isfinite(reference.upperIntegrandLimitS)&&reference.upperIntegrandLimitS>0?0:1,
      0,"count");
  UpperBound(result,"endpoint_samples_missing",reference.endpointDistance.size()==4?0:1,0,"count");
  // W=a(r-y) vanishes linearly at r. The matching zero of G cancels that
  // factor; the integrand tends to P_r s'(r) J(r)/a. Approach the endpoint
  // numerically and compare every sample with the analytic derivative bound.
  long double previous=std::numeric_limits<long double>::infinity();
  for (std::size_t i=0;i<reference.endpointDistance.size();++i) {
    const long double error=reference.endpointRelativeError.at(i);
    const long double bound=reference.endpointRelativeBound.at(i);
    UpperBound(result,"depletion_endpoint_relative_error_"+std::to_string(i),error,bound,"1");
    UpperBound(result,"nondecreasing_endpoint_error_"+std::to_string(i),error>=previous?1:0,0,"count");
    previous=error;
    endpoint << reference.endpointDistance[i] << ',' << error << ',' << bound << '\n';
  }
  Report(result,"depletion_endpoint_integrand_limit",reference.upperIntegrandLimitS,"s");
  CommitCsv(result,"FWE03-one-bin-scale.csv",csv);
  CommitCsv(result,"FWE03-depletion-endpoint.csv",endpoint);
  return result;
}

Descriptor MakeDescriptor(const char* id, const char* name, const char* description,
                          SeedCapability seed, TestCallback callback) {
  Descriptor descriptor;
  descriptor.id=id;
  descriptor.name=name;
  descriptor.group="FWE";
  descriptor.description=description;
  descriptor.initialization=InitializationLevel::None;
  descriptor.supportedBuildModes="standalone C++11 and linked AMPS MPI callbacks";
  descriptor.runtime=RuntimeClass::Routine;
  descriptor.seedPolicy=seed==SeedCapability::Context?
      "TestSeed schema1; fixed default 20606 and keyed independent paths":
      "deterministic independent reference; no random draws";
  descriptor.seedCapability=seed;
  descriptor.repeatSupported=true;
  descriptor.stateIsolation="private stopped fixtures and rank-local evidence";
  descriptor.tags={"finite-wave-energy","controlled-verification"};
  descriptor.callback=callback;
  return descriptor;
}
} // namespace

std::vector<Descriptor> FiniteWaveEnergyDescriptors() {
  return {
    MakeDescriptor("FWE01","Stopped stimulated normal form",
        "Verify a stopped birth-death generator, its keyed clock, and independent exit-time limits.",
        SeedCapability::Context,NormalFormBenchmark),
    MakeDescriptor("FWE02","Wrong-drift negative control",
        "Reject the total-derivative generator using hit probabilities despite balanced energy.",
        SeedCapability::Deterministic,WrongDriftControl),
    MakeDescriptor("FWE03","Independent one-bin stopped reference",
        "Cross-check the anchored scale and exit time with independent quadratures and a depletion limit.",
        SeedCapability::Deterministic,OneBinReferences)
  };
}
} }
