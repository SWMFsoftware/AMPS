#include "sep_finite_wave_jump_validation.h"

#include "sep_finite_wave_identity_validation.h"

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
namespace FiniteWaveFixture {

RC::Spectrum BuildSpectrum(const FWE::OneBinInput& input) {
  constexpr long double c=299792458.0L;
  const long double beta=input.waveSpeedMPerS/c;
  const long double gamma=1/std::sqrt((1-beta)*(1+beta));
  // The fixed reference bin [k_star,8 k_star] and W0=a(r-zeta0) are
  // fixture inputs, derived independently of the candidate RC adapter.
  const long double kStar=std::fabs(input.chargeC)*input.fieldT*gamma/
      input.waveMomentumKgMPerS;
  const long double constraintJ=input.particleWeight*gamma*input.waveSpeedMPerS*
      input.waveMomentumKgMPerS/2;
  RC::Spectrum spectrum;
  spectrum.kEdgesPerM={static_cast<double>(kStar),static_cast<double>(8*kStar)};
  for (auto& helicity:spectrum.magneticEnergyJ) helicity={0};
  spectrum.magneticEnergyJ[1][0]=static_cast<double>(constraintJ*
      (FWE::OneBinUpperPitch-FWE::OneBinInitialPitch));
  spectrum.polarizationResolved=true;
  spectrum.volumeM3=static_cast<double>(input.volumeM3);
  spectrum.meanMagneticFieldT=static_cast<double>(input.fieldT);
  spectrum.alfvenSpeedMPerS=static_cast<double>(input.waveSpeedMPerS);
  spectrum.vacuumPermeabilityHPerM=static_cast<double>(input.vacuumPermeabilityHPerM);
  spectrum.generation=1;
  spectrum.identity="FWE:approved-stopped-proton";
  spectrum.domain.authority=RC::DomainAuthority::ValidationStudy;
  spectrum.domain.provenance="controlled finite-wave-energy comparison";
  return spectrum;
}

RC::Particle MakeOrbitSource() {
  const auto fixture=ApprovedOneBinSource();
  RC::Particle source;
  source.massKg=static_cast<double>(fixture.reference.massKg);
  source.chargeC=static_cast<double>(fixture.reference.chargeC);
  // PrepareOrbit expects plasma-frame momentum relative to the mean field.
  source.parallelMomentumKgMPerS=static_cast<double>(fixture.sourceParallelMomentumKgMPerS);
  source.perpendicularMomentumKgMPerS=static_cast<double>(fixture.sourcePerpendicularMomentumKgMPerS);
  return source;
}

FWE::OneBinContext MakeStoppedContext(double maxStep, bool wrongDrift) {
  const auto fixture=ApprovedOneBinFixture();
  FWE::OneBinOptions options;
  options.helicity=RC::Helicity::Right;
  options.bin=0;
  options.lowerWavePitch=static_cast<double>(FWE::OneBinLowerPitch);
  options.upperWavePitch=static_cast<double>(FWE::OneBinUpperPitch);
  options.maximumPitchStep=maxStep;
  options.particleWeight=static_cast<double>(fixture.particleWeight);
  // The independently bounded stopped meshes have positive rates without
  // subdivision. Disable halvings here so any changed target fails the test.
  options.maximumHalvings=0;
  options.stopped=true;
  options.wrongDriftControl=wrongDrift;
  const auto prepared=FWE::PrepareOneBin(BuildSpectrum(fixture),RC::Branch::AlongB,
      MakeOrbitSource(),options);
  if (prepared.status.code!=FWE::JumpCode::Ok)
    throw std::runtime_error("construct FWE stopped context: "+prepared.status.message);
  return prepared.context;
}

FWE::OneBinState MakeStoppedState(const FWE::OneBinContext& context, double pitch) {
  // A single affine orbit anchor supplies W(zeta)=a(r-zeta) and allows an
  // exactly depleted binary64 endpoint, without accumulating bin roundoff.
  return FWE::MakeOneBinAnchoredState(context,pitch,
      static_cast<double>(FWE::OneBinUpperPitch),0);
}
} // namespace FiniteWaveFixture

namespace {
namespace FF = FiniteWaveFixture;
namespace FWE = FF::FWE;
namespace RC = FF::RC;
using Transport::KeyedRandomStream;
using Transport::KeyedRandomStreamState;

constexpr std::size_t InverseSteps[]={64,128,256};
constexpr std::size_t PathCount=65536;
constexpr std::uint64_t RateTableOperator=UINT64_C(0x46574552415445); // FWERATE
constexpr std::uint64_t PathSeedPurpose=UINT64_C(0x46574550415448); // FWEPATH
constexpr std::uint64_t ClockOperator=UINT64_C(0x465745434c4f43); // FWECLOC
constexpr std::uint64_t ClockSeedPurpose=UINT64_C(0x4657453039524e); // FWE09RN
constexpr long double ProbabilityBounds[]={2.50e-6L,6.40e-7L,1.60e-7L};
constexpr long double TimeBoundS=13.61L;
// Two arithmetic paths compose binary64 RC geometry, a boost, a magnetic
// variance and a frequency. This fixture stays away from all singularities;
// admit only their accumulated arithmetic noise, on the scale of eps.
constexpr long double RcArithmeticGuard=128*std::numeric_limits<double>::epsilon();

Result BaseResult(const char* message) {
  Result result;
  result.status=Status::Pass;
  result.message=message;
  result.configuration={"evidence=private-finite-wave-one-bin-kernel",
      "fixture=approved-RC-FCT-proton-orbit","branch=along-B","helicity=right","bin=0",
      "stopped_wave_pitch=0.25,0.5,0.75","time=plasma-frame seconds",
      "magnetic_energy=J per bin","represented_particle_weight=1e6"};
  return result;
}

void Measure(Result& result, const std::string& name, long double value,
             const char* units, const char* comparison="",
             long double limit=0) {
  result.metrics.push_back({name,static_cast<double>(value),static_cast<double>(limit),
      comparison,units});
  if (!std::isfinite(value) || (comparison[0]=='<' && value>limit) ||
      (comparison[0]=='>' && value<limit)) result.status=Status::Fail;
}

std::ostringstream Table() {
  std::ostringstream table;
  table.imbue(std::locale::classic());
  table << std::setprecision(std::numeric_limits<long double>::max_digits10);
  return table;
}

void SaveTable(Result& result, const std::string& name,
               const std::ostringstream& table) {
  // Native rank/replicate isolation and the dependency-light driver provide
  // a private evidence path. Flush before the file becomes a reported result.
  const auto& directory=GetExecutionContext().artifactDirectory;
  if (directory.empty()) throw std::runtime_error("missing one-bin artifact directory");
  const auto path=directory+"/"+name;
  const auto staging=path+".tmp";
  std::ofstream output(staging);
  output << table.str();
  output.close();
  if (output.fail() || std::rename(staging.c_str(),path.c_str())!=0)
    throw std::runtime_error("unable to publish one-bin table "+path);
  result.artifacts.push_back(path);
}

// Compare against the existing RC plasma-frame coefficient, term by term.
// RC supplies the actual resonance frequency nu [s^-1] for W_ref [J].
// Its header's chart relation is D=(1-zeta^2)nu/(2 Gamma^2) in
// plasma-frame seconds. Dividing by W_ref checks the candidate d [1/(J s)]
// independently, including the time transformation and spectral measure.
long double RcUnitDiffusion(const RC::Spectrum& spectrum,
    const FWE::OneBinContext& context, double pitch) {
  const auto rc=RC::EvaluateResonance(spectrum,context.orbit,pitch);
  if (!rc.status.ok() || !rc.active || rc.bin!=context.settings.bin ||
      rc.helicity!=context.settings.helicity)
    throw std::runtime_error("RC normalization check did not select the declared bin");
  const long double gamma=context.orbit.waveGamma;
  const long double waveJ=spectrum.magneticEnergyJ[1][0];
  return (1.0L-pitch)*(1.0L+pitch)*rc.frequencyPerS/
      (2*gamma*gamma*waveJ);
}

struct MeshResult {
  FWE::StoppedChain chain;
  long double hitUpper=0;
  long double exitTimeS=0;
  long double maxRcCoefficientError=0;
  long double maxPlasmaRateError=0;
  long double maxStoredResidualJ=0;
  long double maxResidualOverBound=0;
};

MeshResult EvaluateMesh(std::size_t inverseStep, bool wrongDrift=false) {
  const std::size_t intervals=inverseStep/2;
  const double step=1.0/static_cast<double>(inverseStep);
  const auto model=FF::MakeStoppedContext(step,wrongDrift);
  const auto spectrum=FF::BuildSpectrum(FF::ApprovedOneBinFixture());
  MeshResult result;
  result.chain.nodes.reserve(intervals+1);
  result.chain.rates.resize(intervals+1);
  for (std::size_t i=0;i<=intervals;++i)
    result.chain.nodes.push_back(FWE::OneBinLowerPitch+i*step);

  // Ask the candidate kernel for each physical state's feasible targets
  // and rates. The approved dyadic aperture makes those exact neighbors.
  // This table is one CTMC: both the tridiagonal backward solve and the
  // keyed Monte Carlo sampler consume the same rates. FWE09 tests the
  // candidate's own complete proposal/clock path independently.
  for (std::size_t i=0;i<=intervals;++i) {
    const double pitch=static_cast<double>(result.chain.nodes[i]);
    const auto state=FF::MakeStoppedState(model,pitch);
    const auto prepared=FWE::PrepareFiniteWaveStep(model,state);
    if (i==0 || i==intervals) {
      if (prepared.status.code!=FWE::JumpCode::Absorbing ||
          prepared.rates.plusPerS!=0 || prepared.rates.minusPerS!=0 ||
          (i==intervals && state.magneticEnergyJ!=0))
        throw std::runtime_error("A2 stopped chain lost a zero-rate endpoint");
      continue;
    }
    if (prepared.status.code!=FWE::JumpCode::Ok)
      throw std::runtime_error("unresolved dyadic one-bin mesh: "+prepared.status.message);
    if (prepared.minus.state.wavePitch!=result.chain.nodes[i-1] ||
        prepared.plus.state.wavePitch!=result.chain.nodes[i+1] ||
        (i+1==intervals &&
          (!prepared.plus.depletion || prepared.plus.state.magneticEnergyJ!=0)))
      throw std::runtime_error("one-bin proposal changed a dyadic neighbor or missed depletion");
    result.chain.rates[i]=prepared.rates;
    const long double unitDiffusion=RcUnitDiffusion(spectrum,model,pitch);
    const auto error=std::fabs(prepared.coefficients.d-unitDiffusion)/unitDiffusion;
    if (!std::isfinite(error)) throw std::runtime_error("nonfinite RC coefficient check");
    result.maxRcCoefficientError=std::max(result.maxRcCoefficientError,error);

    if (!wrongDrift) {
      // D in plasma-frame s^-1 follows from the fixed-wave RC frequency and
      // the actual stored W. For positive wave pitch, b/D is the log
      // derivative of Jd, proportional to (1-zeta^2)/zeta within the bin.
      // Check the absolute q±=D/h^2(1±h b/(2D)) on the declared dyadic mesh.
      // A common time factor in the candidate D and b would pass a hit
      // probability test and evade a loose exit-time convergence gate.
      const long double zeta=pitch;
      const long double beta=-2*zeta/((1-zeta)*(1+zeta))-1/zeta;
      const long double rateScale=unitDiffusion*state.magneticEnergyJ/(step*step);
      const long double expectedPlus=rateScale*(1+step*beta/2);
      const long double expectedMinus=rateScale*(1-step*beta/2);
      const long double rateError=std::max(
          std::fabs(prepared.rates.plusPerS-expectedPlus)/expectedPlus,
          std::fabs(prepared.rates.minusPerS-expectedMinus)/expectedMinus);
      if (!std::isfinite(rateError)) throw std::runtime_error("nonfinite plasma-time rate check");
      result.maxPlasmaRateError=std::max(result.maxPlasmaRateError,rateError);
    }

    // A wrong probability generator can still conserve every accepted
    // represented-particle plus wave transfer. Measure that actual ledger
    // from the staged storage increments on both edges of each node.
    for (const auto* target : {&prepared.minus,&prepared.plus}) {
      const long double residual=std::fabs(target->encodedEnergyChangeJ+
          2*target->actualMagneticChangeJ);
      const long double bound=target->totalEnergyRoundoffBoundJ;
      if (!std::isfinite(residual) || !std::isfinite(bound) || !(bound>0))
        throw std::runtime_error("one-bin event failed to declare an operand roundoff bound");
      result.maxStoredResidualJ=std::max(result.maxStoredResidualJ,residual);
      result.maxResidualOverBound=std::max(result.maxResidualOverBound,residual/bound);
    }
  }

  FWE::StoppedSolution solution;
  const auto solved=FWE::SolveStopped(result.chain,&solution);
  if (!solved.ok()) throw std::runtime_error("A2 stopped backward solve: "+solved.message);
  const auto initial=intervals/2;
  result.hitUpper=1-solution.lowerHitProbability.at(initial);
  result.exitTimeS=solution.meanExitTimeS.at(initial);
  return result;
}

FWE::OneBinReference Reference() {
  FWE::OneBinReference reference;
  if (!FWE::EvaluateOneBin(FF::ApprovedOneBinFixture(),&reference))
    throw std::runtime_error("independent FWE03 reference is unresolved");
  return reference;
}

enum class Observable { Probability, ExitTime };

Result StoppedConvergence(Observable observable) {
  const bool probability=observable==Observable::Probability;
  Result result=BaseResult(probability?
      "one-bin upper-hit law converges to the independent scale solution":
      "one-bin exit time and RC plasma-frame normalization agree with independent references");
  result.hasSeed=true;
  // Default seeds share the coarsest ensemble for FWE05 and FWE06. An
  // explicit --seed derives distinct per-ID realizations by registry policy.
  result.seed=TestSeed(20606,PathSeedPurpose);
  result.configuration.insert(result.configuration.end(),{
    "inverse_pitch_steps=64,128,256","coarsest_paths=65536",
    "monte_carlo_gate=6 standard errors against candidate rate table"});
  const auto reference=Reference();
  const long double exact=probability?reference.upperHitProbability:reference.gaussKronrod.value;
  const char* units=probability?"1":"s";
  auto table=Table();
  table << "inverse_pitch_step,discrete_" << (probability?"P_r":"time_s")
        << ",monte_carlo,standard_error,independent_reference,absolute_error\n";
  long double errors[3]={0,0,0};
  for (std::size_t k=0;k<3;++k) {
    const auto mesh=EvaluateMesh(InverseSteps[k]);
    const auto suffix="_inverse_h"+std::to_string(InverseSteps[k]);
    const long double discrete=probability?mesh.hitUpper:mesh.exitTimeS;
    errors[k]=std::fabs(discrete-exact);
    Measure(result,"RC_per_magnetic_joule_relative_error"+suffix,
        mesh.maxRcCoefficientError,"1","<=",RcArithmeticGuard);
    if (probability) {
      Measure(result,"hit_absolute_error"+suffix,errors[k],"1","<=",ProbabilityBounds[k]);
    } else {
      Measure(result,"exit_time_absolute_error"+suffix,errors[k],"s");
      Measure(result,"plasma_time_rate_relative_error"+suffix,
          mesh.maxPlasmaRateError,"1","<=",RcArithmeticGuard);
    }
    table << InverseSteps[k] << ',' << discrete << ',';
    if (k==0) {
      const auto sample=FF::SampleStoppedChain(mesh.chain,(mesh.chain.nodes.size()-1)/2,
          PathCount,result.seed,RateTableOperator);
      Measure(result,"incomplete_or_out_of_domain_paths",PathCount-sample.completed,"count","<=",0);
      if (sample.completed<2) throw std::runtime_error("too few one-bin paths for sampling uncertainty");
      // Bernoulli variance uses the discrete probability. Exit-time standard
      // error uses the centered sums from the 65,536 completed paths.
      const long double measured=probability?
          static_cast<long double>(sample.completed-sample.lowerHits)/sample.completed:
          sample.meanExitTimeS;
      const long double error=probability?
          std::sqrt(discrete*(1-discrete)/sample.completed):
          std::sqrt(sample.timeSumSquaresS2/(static_cast<long double>(sample.completed)*
                    (sample.completed-1)));
      Measure(result,"monte_carlo_value",measured,units);
      Measure(result,"monte_carlo_distance_standard_errors",
          std::fabs(measured-discrete)/error,"standard error","<=",6);
      table << measured << ',' << error << ',';
    } else table << ",,";
    table << exact << ',' << errors[k] << '\n';
  }

  // These outward bounds predate all candidate runs and come from the
  // independent scale recurrence and Green sum in plan section 4.2.1.
  const long double minimumOrder=probability?1.980L:0.980L;
  const long double maximumOrder=probability?2.010L:1.000L;
  for (std::size_t k=0;k<2;++k) {
    const auto observed=EstimateRefinementOrder(static_cast<double>(errors[k]),
        static_cast<double>(errors[k+1]),1.0/InverseSteps[k],1.0/InverseSteps[k+1]);
    const auto suffix="_"+std::to_string(InverseSteps[k])+"_to_"+
        std::to_string(InverseSteps[k+1]);
    const long double order=observed.valid?observed.observedOrder:
        std::numeric_limits<long double>::quiet_NaN();
    Measure(result,"order_lower"+suffix,order,"1",">=",minimumOrder);
    Measure(result,"order_upper"+suffix,order,"1","<=",maximumOrder);
    Measure(result,"nondecreasing_error"+suffix,errors[k+1]>=errors[k]?1:0,"count","<=",0);
  }
  if (!probability) Measure(result,"finest_exit_time_absolute_error",errors[2],"s","<=",TimeBoundS);
  SaveTable(result,probability?"FWE05-stopped-hit.csv":"FWE06-stopped-time.csv",table);
  return result;
}

Result WrongOrbitDrift() {
  Result result=BaseResult("total derivative fails each hit-probability gate with conserved event energy");
  result.configuration.push_back("negative_control=b_fixed-a*d");
  const auto reference=Reference();
  auto table=Table();
  table << "inverse_pitch_step,wrong_hit_probability,reference,absolute_error,correct_bound,"
           "max_stored_energy_residual_J,max_residual_over_roundoff_bound\n";
  for (std::size_t k=0;k<3;++k) {
    const auto mesh=EvaluateMesh(InverseSteps[k],true);
    const auto suffix="_inverse_h"+std::to_string(InverseSteps[k]);
    // Changing b to b-a*d changes only rate selection. The separately
    // measured represented-particle transfer and actual bin debit still
    // close. Demand rejection on every mesh by its frozen positive gate.
    const long double error=std::fabs(mesh.hitUpper-reference.upperHitProbability);
    Measure(result,"wrong_hit_probability"+suffix,mesh.hitUpper,"1");
    Measure(result,"bad_drift_accepted"+suffix,error<=ProbabilityBounds[k]?1:0,"count","<=",0);
    Measure(result,"maximum_stored_energy_residual"+suffix,mesh.maxStoredResidualJ,"J");
    Measure(result,"residual_over_roundoff_bound"+suffix,mesh.maxResidualOverBound,"1","<=",1);
    table << InverseSteps[k] << ',' << mesh.hitUpper << ',' << reference.upperHitProbability
          << ',' << error << ',' << ProbabilityBounds[k] << ',' << mesh.maxStoredResidualJ
          << ',' << mesh.maxResidualOverBound << '\n';
  }
  SaveTable(result,"FWE07-wrong-orbit-drift.csv",table);
  return result;
}

void EncodeClockEvent(std::ostringstream& output, std::size_t event,
                      const FWE::OneBinStep& step) {
  // Hex-float encodings compare every numerical bit without comparing C++
  // padding. Include the absolute event time and all persisted clock/key
  // values used by subsequent events, as well as stored momentum and bin.
  output << event << ',' << std::hexfloat << step.clock.nowS << ','
      << step.state.wavePitch << ',' << step.state.magneticEnergyJ << ','
      << step.state.anchorWavePitch << ',' << step.state.anchorMagneticJ << ','
      << step.event.after.parallelMomentumKgMPerS << ','
      << step.event.after.perpendicularMomentumKgMPerS << ','
      << step.clock.anchorTimeS << ',' << step.clock.anchorOpticalDepth << ','
      << step.clock.ratePerS << ',' << step.clock.deadlineS << ','
      << step.clock.armed << ',' << step.random.schema << ',' << step.random.keyIdentity << ','
      << step.random.integerState << ',' << step.random.hasSpareNormal << ','
      << step.random.spareNormal << '\n';
}

struct PathTrace {
  std::string bytes;
  std::string failure;
  std::size_t events=0, cuts=0;
};

PathTrace TracePath(const FWE::OneBinContext& model, std::uint64_t seed,
                   std::size_t particle, bool cutAndRestart) {
  const long double full=std::numeric_limits<long double>::infinity();
  auto state=FF::MakeStoppedState(model,static_cast<double>(FWE::OneBinInitialPitch));
  FWE::OneBinClock clock;
  KeyedRandomStream random(seed,particle,ClockOperator,0);
  auto output=Table();
  PathTrace path;
  // A rejected transition or an invalid checkpoint returned by the clock
  // is failed physics-path evidence. Keep the trace through the last valid
  // event, with its logical particle and event index for diagnosis.
  const auto fail=[&](const std::string& reason) {
    path.bytes=output.str();
    path.failure="particle "+std::to_string(particle)+", event "+
        std::to_string(path.events)+", "+reason;
    return path;
  };
  const std::size_t maximumEvents=128*(InverseSteps[0]/2)*(InverseSteps[0]/2);
  while (path.events<maximumEvents) {
    const auto complete=FWE::AdvanceOneBin(model,state,clock,random,full);
    if (complete.status.code==FWE::JumpCode::Absorbing) {
      path.bytes=output.str();
      return path;
    }
    if (complete.status.code!=FWE::JumpCode::Ok || !complete.jumped ||
        !(complete.clock.nowS>clock.nowS))
      return fail("one-bin full step did not advance to an event "+complete.status.message);
    auto accepted=complete;
    if (cutAndRestart) {
      const long double start=clock.nowS;
      const long double interval=complete.clock.nowS-start;
      // Distinct non-dyadic cut fractions test persisted residual hazard,
      // not the exact halves for which a naive arithmetic split can hide.
      for (const long double fraction : {7.0L/29, 3.0L/7, 11.0L/13}) {
        const long double cut=start+fraction*interval;
        const auto waiting=FWE::AdvanceOneBin(model,state,clock,random,cut);
        const auto depth=FWE::ResidualOpticalDepth(waiting.clock);
        if (waiting.status.code!=FWE::JumpCode::Ok || waiting.jumped ||
            waiting.clock.nowS!=cut || !(depth>0) ||
            waiting.state.wavePitch!=state.wavePitch ||
            waiting.state.magneticEnergyJ!=state.magneticEnergyJ)
          return fail("one-bin cut failed to preserve the pending event");
        // Restore the persisted clock and RNG in fresh process-like values.
        // The anchor and deadline keep falling inside one constant-rate
        // interval from changing the physical timestamp or selected mark.
        state=waiting.state;
        clock=waiting.clock;
        random=KeyedRandomStream(seed,particle,ClockOperator,0);
        const auto restored=random.RestoreState(waiting.random);
        if (!restored.ok()) return fail("cut returned an invalid keyed checkpoint "+restored.message);
        ++path.cuts;
      }
      accepted=FWE::AdvanceOneBin(model,state,clock,random,complete.clock.nowS);
      if (accepted.status.code!=FWE::JumpCode::Ok || !accepted.jumped)
        return fail("restarted clock missed its exact event deadline");
    }
    EncodeClockEvent(output,path.events,accepted);
    state=accepted.state;
    clock=accepted.clock;
    const auto restored=random.RestoreState(accepted.random);
    if (!restored.ok()) return fail("event returned an invalid keyed checkpoint "+restored.message);
    ++path.events;
  }
  return fail("one-bin clock path exceeded its declared work guard");
}

Result ClockReproducibility() {
  Result result=BaseResult("one-bin marks, stored states, and event timestamps survive cuts and restart");
  result.hasSeed=true;
  result.seed=TestSeed(20606,ClockSeedPurpose);
  constexpr std::size_t particles=8;
  const auto model=FF::MakeStoppedContext(1.0/InverseSteps[0]);
  std::vector<PathTrace> first;
  std::size_t failedPaths=0;
  const auto trace=[&](std::size_t particle, bool restart) {
    auto path=TracePath(model,result.seed,particle,restart);
    if (!path.failure.empty() && ++failedPaths==1) result.message=path.failure;
    return path;
  };
  auto evidence=Table();
  evidence << "particle," << "event,time_s,pitch,magnetic_J,anchor_pitch,anchor_J,"
      "p_parallel_kg_m_per_s,p_perp_kg_m_per_s,clock_anchor_s,anchor_tau,rate_per_s,deadline_s,armed,"
      "random_schema,key,integer_state,has_spare,spare_normal\n";
  for (std::size_t particle=0;particle<particles;++particle) {
    first.push_back(trace(particle,false));
    std::istringstream records(first.back().bytes);
    for (std::string row;std::getline(records,row);) evidence << particle << ',' << row << '\n';
  }
  std::size_t replayDifferences=0, cutDifferences=0, reorderedDifferences=0, cuts=0, events=0;
  for (std::size_t particle=0;particle<particles;++particle) {
    const auto rerun=trace(particle,false);
    const auto restarted=trace(particle,true);
    const auto& original=first[particle];
    replayDifferences+=!original.failure.empty() || !rerun.failure.empty() || rerun.bytes!=original.bytes;
    cutDifferences+=!original.failure.empty() || !restarted.failure.empty() || restarted.bytes!=original.bytes;
    cuts+=restarted.cuts;
    events+=original.events;
  }
  for (std::size_t i=particles;i>0;--i) {
    const auto particle=i-1;
    const auto reordered=trace(particle,false);
    const auto& original=first[particle];
    reorderedDifferences+=!original.failure.empty() || !reordered.failure.empty() ||
        reordered.bytes!=original.bytes;
  }
  Measure(result,"clock_path_invariant_failures",failedPaths,"count","<=",0);
  Measure(result,"fixed_seed_path_differences",replayDifferences,"count","<=",0);
  Measure(result,"split_restart_path_differences",cutDifferences,"count","<=",0);
  Measure(result,"reordered_particle_path_differences",reorderedDifferences,"count","<=",0);
  Measure(result,"event_records_compared",events,"count",">=",particles);
  Measure(result,"cut_restart_count",cuts,"count",">=",3*events);
  SaveTable(result,"FWE09-clock-paths.csv",evidence);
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
  descriptor.stateIsolation="private one-bin finite-wave proposals and rank-local evidence";
  descriptor.tags={"finite-wave-energy","controlled-verification"};
  descriptor.callback=callback;
  return descriptor;
}
} // namespace

std::vector<Descriptor> FiniteWaveJumpDescriptors() {
  auto descriptors=FiniteWaveIdentityDescriptors();
  descriptors.push_back(MakeDescriptor("FWE05","Finite-wave one-bin hit probability",
      "Check stopped one-bin hit probability against an independent scale reference.",
      SeedCapability::Context,[]{return StoppedConvergence(Observable::Probability);}));
  descriptors.push_back(MakeDescriptor("FWE06","Finite-wave one-bin exit time",
      "Check stopped one-bin exit time and plasma-frame RC coefficient normalization.",
      SeedCapability::Context,[]{return StoppedConvergence(Observable::ExitTime);}));
  descriptors.push_back(MakeDescriptor("FWE07","Finite-wave one-bin wrong drift",
      "Reject the total derivative on every pitch mesh despite its conserved event ledger.",
      SeedCapability::Deterministic,WrongOrbitDrift));
  descriptors.push_back(MakeDescriptor("FWE09","Finite-wave one-bin reproducible event clock",
      "Compare event records, times, and keyed state across replay, cuts, and path order.",
      SeedCapability::Context,ClockReproducibility));
  return descriptors;
}
} }
