#include "sep_finite_wave_identity_validation.h"

#include "sep_finite_wave_jump_validation.h"

#include <algorithm>
#include <array>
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
namespace RC = Transport::ResonantCollision;
namespace Fixture = FiniteWaveFixture;
using Transport::KeyedRandomStream;
using Transport::KeyedRandomStreamState;

constexpr long double LightSpeedMPerS = 299792458.0L;
constexpr long double UnitRoundoff = std::numeric_limits<double>::epsilon()/2.0L;
constexpr double PitchStep = 1.0/64.0;
constexpr std::size_t EventCount = 65536;
constexpr std::uint64_t IdentityPurpose = UINT64_C(0x46574530344944); // FWE04ID
constexpr std::uint64_t BoundaryPurpose = UINT64_C(0x46574530384244); // FWE08BD
constexpr long double FullEvent = std::numeric_limits<long double>::infinity();

Result Verification(std::uint64_t purpose) {
  Result result;
  result.status = Status::Pass;
  result.seed = TestSeed(20606,purpose);
  result.hasSeed = true;
  result.configuration = {"evidence=one-bin-private-collision-verification",
                          "frame=plasma-frame momentum and time",
                          "wave_storage=magnetic energy [J], binary64"};
  return result;
}

void Gate(Result& result, const char* name, long double value, long double limit,
          const char* comparison, const char* units) {
  result.metrics.push_back({name,static_cast<double>(value),
                            static_cast<double>(limit),comparison,units});
  // The status and machine-readable metric enforce precisely the same bound.
  // A NaN residual provides no evidence of an identity.
  const bool pass = comparison[0]=='<' ? value<=limit :
                    comparison[0]=='>' ? value>limit : value==limit;
  if (!std::isfinite(value) || !pass) result.status = Status::Fail;
}

std::ostringstream Csv() {
  std::ostringstream stream;
  stream.imbue(std::locale::classic());
  stream << std::setprecision(std::numeric_limits<long double>::max_digits10);
  return stream;
}

void Publish(Result& result, const char* name, const std::ostringstream& table) {
  // Registry execution provides an isolated directory per rank and replicate.
  // An interrupted write cannot masquerade as a complete evidence table.
  const auto& directory = GetExecutionContext().artifactDirectory;
  if (directory.empty()) throw std::runtime_error("missing FWE artifact directory");
  const std::string path = directory + "/" + name;
  const std::string temporary = path + ".tmp";
  std::ofstream stream(temporary);
  stream << table.str();
  stream.close();
  if (stream.fail() || std::rename(temporary.c_str(),path.c_str())!=0)
    throw std::runtime_error("could not publish FWE evidence " + path);
  result.artifacts.push_back(path);
}

bool SameFloating(long double left, long double right) {
  return (left==right && std::signbit(left)==std::signbit(right)) ||
         (std::isnan(left) && std::isnan(right));
}

bool SameStorage(const FWE::OneBinState& left, const FWE::OneBinState& right) {
  return SameFloating(left.wavePitch,right.wavePitch) &&
         SameFloating(left.magneticEnergyJ,right.magneticEnergyJ) &&
         SameFloating(left.anchorWavePitch,right.anchorWavePitch) &&
         SameFloating(left.anchorMagneticJ,right.anchorMagneticJ);
}

bool SameClock(const FWE::OneBinClock& left, const FWE::OneBinClock& right) {
  return left.armed==right.armed && SameFloating(left.nowS,right.nowS) &&
         SameFloating(left.anchorTimeS,right.anchorTimeS) &&
         SameFloating(left.anchorOpticalDepth,right.anchorOpticalDepth) &&
         SameFloating(left.ratePerS,right.ratePerS) &&
         SameFloating(left.deadlineS,right.deadlineS);
}

bool SameStream(const KeyedRandomStreamState& left, const KeyedRandomStreamState& right) {
  return left.schema==right.schema && left.keyIdentity==right.keyIdentity &&
         left.integerState==right.integerState &&
         left.hasSpareNormal==right.hasSpareNormal &&
         SameFloating(left.spareNormal,right.spareNormal);
}

FWE::OneBinOptions StandardOptions(const FWE::OneBinInput& fixture) {
  FWE::OneBinOptions options;
  options.helicity = RC::Helicity::Right;
  options.bin = 0;
  options.lowerWavePitch = static_cast<double>(FWE::OneBinLowerPitch);
  options.upperWavePitch = static_cast<double>(FWE::OneBinUpperPitch);
  options.maximumPitchStep = PitchStep;
  options.particleWeight = static_cast<double>(fixture.particleWeight);
  options.maximumHalvings = 8;
  options.stopped = true;
  return options;
}

FWE::OneBinContext ValidContext(const RC::Spectrum& spectrum, RC::Branch branch,
                               const RC::Particle& source,
                               const FWE::OneBinOptions& options) {
  const auto prepared = FWE::PrepareOneBin(spectrum,branch,source,options);
  if (!prepared.status.ok())
    throw std::runtime_error("could not prepare A2 identity fixture: " + prepared.status.message);
  return prepared.context;
}

long double TotalEnergy(long double mass, long double parallel, long double perpendicular) {
  // Relativistic total energy E=sqrt((m c^2)^2 + c^2 |p|^2), in joules.
  // Use hypot to keep this evaluator independent of the orbit's affine E(zeta).
  const long double c = LightSpeedMPerS;
  return std::hypot(mass*c*c,c*std::hypot(parallel,perpendicular));
}

struct OrbitReference {
  long double speed;
  long double gamma;
  long double waveMomentum;
};

OrbitReference IndependentOrbit(const RC::Particle& source, long double speed) {
  // Boost the fixture's plasma-frame momentum into the wave frame along B:
  // p'_parallel=Gamma(p_parallel-u E/c^2) and p'_perp=p_perp. For the
  // approved proton fixture |u|/v=0.02 and |mu|=0.4, so the parallel boost
  // subtracts about 5% of the input parallel term. The boost, norm, and
  // subsequent event increment stay well conditioned in both directions.
  const long double c = LightSpeedMPerS;
  const long double gamma = 1/std::sqrt(1-(speed/c)*(speed/c));
  const long double parallel = source.parallelMomentumKgMPerS;
  const long double perpendicular = source.perpendicularMomentumKgMPerS;
  const long double energy = TotalEnergy(source.massKg,parallel,perpendicular);
  return {speed,gamma,std::hypot(gamma*(parallel-speed*energy/(c*c)),perpendicular)};
}

struct Residuals {
  long double canonicalEnergy = 0;
  long double canonicalParallel = 0;
  long double encodedEnergy = 0;
  long double encodedParallel = 0;
  long double waveStorage = 0;
  long double actualEnergy = 0;
  long double actualParallel = 0;
  long double doubledDebit = std::numeric_limits<long double>::infinity();
  long double moments = 0;
};

long double BoundFraction(long double difference, long double limit) {
  if (!std::isfinite(difference) || !std::isfinite(limit) || limit<0)
    return std::numeric_limits<long double>::infinity();
  if (limit==0) return difference==0 ? 0 : std::numeric_limits<long double>::infinity();
  return std::fabs(difference)/limit;
}

long double MomentBoundFraction(const FWE::OneBinState& state,
                                const FWE::PreparedFiniteWaveStep& prepared) {
  // Use the encoded neighbor distances, including a shortened drain. In
  // plasma-frame seconds, E[d zeta]/dt=q+ h+ - q- h-=b and
  // E[(d zeta)^2]/dt=q+ h+^2 + q- h-^2=2D. Bound the first
  // residual by the magnitudes of its cancelling operand terms.
  const long double hMinus=static_cast<long double>(state.wavePitch)-prepared.minus.state.wavePitch;
  const long double hPlus=static_cast<long double>(prepared.plus.state.wavePitch)-state.wavePitch;
  const long double down=prepared.rates.minusPerS*hMinus;
  const long double up=prepared.rates.plusPerS*hPlus;
  const long double twiceDiffusion=2*prepared.coefficients.diffusion;
  return std::max(
      BoundFraction(up-down-prepared.coefficients.drift,
                    64*UnitRoundoff*(up+down+std::fabs(prepared.coefficients.drift))),
      BoundFraction(up*hPlus+down*hMinus-twiceDiffusion,64*UnitRoundoff*twiceDiffusion));
}

bool AuditEvent(const FWE::OneBinState& state, const FWE::OneBinStep& step,
                const FWE::PreparedFiniteWaveStep& prepared,
                const OrbitReference& orbit, long double weight, RC::Branch branch,
                Residuals* worst) {
  const auto& event = step.event;
  const auto& exchange = event.exchange;
  const long double deltaPitch = static_cast<long double>(step.state.wavePitch)-state.wavePitch;
  const long double canonicalParallel = weight*orbit.gamma*orbit.waveMomentum*deltaPitch;
  const long double canonicalEnergy = orbit.speed*canonicalParallel;
  const long double canonicalMagnetic = -canonicalEnergy/2;
  const long double waveBefore = state.magneticEnergyJ;
  const long double waveAfter = step.state.magneticEnergyJ;
  const long double magneticEncoded = waveAfter-waveBefore;

  // Recover energy directly from the binary64 particle record. A difference
  // of rest-mass-dominated energies would lose precision. Rationalizing
  // Delta E gives c^2 Delta(p^2)/(E_after+E_before); use factored square
  // differences to avoid subtracting nearly equal p^2. Multiplying by w
  // produces represented joules. The plasma-frame parallel momentum audit
  // separately uses w times the stored parallel difference [kg m/s].
  const long double parallelBefore = event.before.parallelMomentumKgMPerS;
  const long double parallelAfter = event.after.parallelMomentumKgMPerS;
  const long double perpendicularBefore = event.before.perpendicularMomentumKgMPerS;
  const long double perpendicularAfter = event.after.perpendicularMomentumKgMPerS;
  const long double totalBefore = TotalEnergy(event.before.massKg,parallelBefore,perpendicularBefore);
  const long double totalAfter = TotalEnergy(event.after.massKg,parallelAfter,perpendicularAfter);
  const long double encodedParallel = weight*(parallelAfter-parallelBefore);
  const long double differenceOfSquares =
      (parallelAfter-parallelBefore)*(parallelAfter+parallelBefore) +
      (perpendicularAfter-perpendicularBefore)*(perpendicularAfter+perpendicularBefore);
  const long double c = LightSpeedMPerS;
  const long double encodedEnergy = weight*c*c*differenceOfSquares/(totalBefore+totalAfter);

  // Predeclared roundoff bounds from the two endpoint operands. The
  // well-conditioned fixture orbit uses fewer than 32 rounded operations;
  // 64 u64 bounds the canonical change including the two independent boost
  // paths. The represented momentum and energy use 32 u64 times the endpoint
  // momentum scale or sum_i |p_i dE/dp_i|, with dE/dp_i=c^2 p_i/E.
  // The wave budget is an affine evaluation and two binary64 endpoint stores.
  // Its independent audit uses 8 u64 times the sum of those stored magnitudes.
  const long double canonicalEnergyBound = 64*UnitRoundoff*std::fabs(canonicalEnergy);
  const long double canonicalParallelBound = 64*UnitRoundoff*std::fabs(canonicalParallel);
  const long double encodedParallelBound = 32*UnitRoundoff*weight*
      (std::fabs(parallelBefore)+std::fabs(parallelAfter));
  const long double encodedEnergyBound = 32*UnitRoundoff*weight*c*c*
      ((parallelBefore*parallelBefore+perpendicularBefore*perpendicularBefore)/totalBefore+
       (parallelAfter*parallelAfter+perpendicularAfter*perpendicularAfter)/totalAfter);
  const long double waveStorageBound = 8*UnitRoundoff*(std::fabs(waveBefore)+std::fabs(waveAfter));

  worst->canonicalEnergy = std::max({worst->canonicalEnergy,
      BoundFraction(event.canonicalEnergyChangeJ-canonicalEnergy,canonicalEnergyBound),
      BoundFraction(exchange.particleEnergyChangeJ-canonicalEnergy,canonicalEnergyBound),
      BoundFraction(exchange.magneticEnergyChangeJ-canonicalMagnetic,canonicalEnergyBound/2),
      BoundFraction(exchange.particleEnergyChangeJ+2.0L*exchange.magneticEnergyChangeJ,
                    canonicalEnergyBound)});
  worst->canonicalParallel = std::max({worst->canonicalParallel,
      BoundFraction(event.canonicalParallelMomentumChangeKgMPerS-canonicalParallel,
                    canonicalParallelBound),
      BoundFraction(event.canonicalParallelMomentumChangeKgMPerS+
                        2.0L*exchange.magneticEnergyChangeJ/orbit.speed,canonicalParallelBound)});
  worst->encodedEnergy = std::max({worst->encodedEnergy,
      BoundFraction(encodedEnergy-canonicalEnergy,encodedEnergyBound+canonicalEnergyBound),
      BoundFraction(encodedEnergy-event.canonicalEnergyChangeJ,event.particleEnergyRoundoffBoundJ),
      BoundFraction(encodedEnergy-event.encodedEnergyChangeJ,
                    64*std::numeric_limits<long double>::epsilon()*std::fabs(encodedEnergy))});
  worst->encodedParallel = std::max({worst->encodedParallel,
      BoundFraction(encodedParallel-canonicalParallel,encodedParallelBound+canonicalParallelBound),
      BoundFraction(encodedParallel-event.canonicalParallelMomentumChangeKgMPerS,
                    event.parallelMomentumRoundoffBoundKgMPerS),
      BoundFraction(encodedParallel-event.encodedParallelMomentumChangeKgMPerS,
                    64*std::numeric_limits<long double>::epsilon()*std::fabs(encodedParallel))});
  worst->waveStorage = std::max({worst->waveStorage,
      BoundFraction(magneticEncoded-canonicalMagnetic,waveStorageBound+canonicalEnergyBound/2),
      BoundFraction(magneticEncoded+event.canonicalEnergyChangeJ/2,event.magneticRoundoffBoundJ),
      BoundFraction(magneticEncoded-event.actualMagneticChangeJ,0)});
  const long double actualEnergyResidual = encodedEnergy+2*magneticEncoded;
  const long double wavePseudomomentum = 2*magneticEncoded/orbit.speed;
  const long double actualParallelResidual = encodedParallel+wavePseudomomentum;
  const long double workingRoundoff = 64*std::numeric_limits<long double>::epsilon();
  worst->actualEnergy = std::max({worst->actualEnergy,
      BoundFraction(actualEnergyResidual,encodedEnergyBound+2*waveStorageBound),
      BoundFraction(actualEnergyResidual,event.totalEnergyRoundoffBoundJ),
      BoundFraction(actualEnergyResidual-event.totalEnergyResidualJ,
                    workingRoundoff*(std::fabs(encodedEnergy)+2*std::fabs(magneticEncoded)))});
  worst->actualParallel = std::max({worst->actualParallel,
      BoundFraction(actualParallelResidual,
                    encodedParallelBound+2*waveStorageBound/std::fabs(orbit.speed)),
      BoundFraction(actualParallelResidual,event.canonicalPseudomomentumRoundoffBoundKgMPerS),
      BoundFraction(actualParallelResidual-event.canonicalPseudomomentumResidualKgMPerS,
                    workingRoundoff*(std::fabs(encodedParallel)+std::fabs(wavePseudomomentum)))});

  // The deliberate double-weight negative control only flips the bookkeeping
  // wire. Score the energy residual using the original operand bound and
  // bypass positivity, so a negative reservoir cannot cause a false success.
  const long double doubleWeightedResidual = canonicalEnergy+2*weight*canonicalMagnetic;
  worst->doubledDebit = std::min(worst->doubledDebit,
                                BoundFraction(doubleWeightedResidual,canonicalEnergyBound));

  const long double hMinus = static_cast<long double>(state.wavePitch)-prepared.minus.state.wavePitch;
  const long double hPlus = static_cast<long double>(prepared.plus.state.wavePitch)-state.wavePitch;
  worst->moments = std::max(worst->moments,MomentBoundFraction(state,prepared));

  return deltaPitch!=0 && waveAfter>=0 && hMinus>0 && hPlus>0 &&
         prepared.rates.minusPerS>=0 && prepared.rates.plusPerS>=0 &&
         std::isfinite(prepared.rates.minusPerS) && std::isfinite(prepared.rates.plusPerS) &&
         exchange.branch==branch && exchange.helicity==RC::Helicity::Right && exchange.bin==0 &&
         (SameStorage(step.state,prepared.plus.state) || SameStorage(step.state,prepared.minus.state));
}

void CheckMagneticDebitAudit(Result& result, const RC::Spectrum& spectrum,
                             const RC::Particle& source, const FWE::OneBinInput& fixture) {
  const auto context = ValidContext(spectrum,RC::Branch::AlongB,source,StandardOptions(fixture));
  const auto start = Fixture::MakeStoppedState(context,0.5);
  const auto prepared = FWE::PrepareFiniteWaveStep(context,start);
  const auto& target = prepared.plus;
  const long double debit = -target.canonicalEnergyChangeJ/2;
  // On this interior fixture, W_after=W_before+2*debit is still positive.
  // Feed it to the same audit called by StageTarget before the mark is
  // drawn. Corrupt bin storage and the magnetic exchange wire separately
  // to distinguish rejection for a wrong amount from sign or positivity.
  const double doubledStore = static_cast<double>(start.magneticEnergyJ+2*debit);
  const double doubledWire = static_cast<double>(2*debit);
  const auto audit = [&](double storage, double wire) {
    return FWE::AuditOneBinMagneticTransfer(start.magneticEnergyJ,storage,
        target.canonicalEnergyChangeJ,wire,target.magneticRoundoffBoundJ).code;
  };
  const double stored = target.state.magneticEnergyJ;
  const double wire = target.exchange.magneticEnergyChangeJ;
  Gate(result,"invalid_staged_magnetic_debit_control",
      prepared.status.code!=FWE::JumpCode::Ok || target.depletion || debit>=0 ||
      doubledStore<=0 || doubledStore==stored || doubledWire==wire ||
      audit(stored,wire)!=FWE::JumpCode::Ok,0,"==","count");
  Gate(result,"kernel_audit_accepted_doubled_stored_debit",
      audit(doubledStore,wire)!=FWE::JumpCode::Unresolved,0,"==","count");
  Gate(result,"kernel_audit_accepted_doubled_wire_debit",
      audit(stored,doubledWire)!=FWE::JumpCode::Unresolved,0,"==","count");
}

Result PerEventIdentities() {
  Result result = Verification(IdentityPurpose);
  result.configuration.push_back("ensemble=65536 independent events, two branches and nonunit weights");
  const auto fixture = Fixture::ApprovedOneBinFixture();
  const auto source = Fixture::MakeOrbitSource();
  auto spectrum = Fixture::BuildSpectrum(fixture);
  // Seed an equal witness only in the opposite branch's right-handed bin.
  // These are separate private trajectories, not a shared-bin evolution.
  spectrum.magneticEnergyJ[3][0] = spectrum.magneticEnergyJ[1][0];
  auto table = Csv();
  table << "branch,weight,positive_energy_changes,negative_energy_changes,rejected_events,"
           "canonical_energy_bound_fraction,canonical_parallel_bound_fraction,"
           "encoded_energy_bound_fraction,encoded_parallel_bound_fraction,"
           "wave_storage_bound_fraction,actual_energy_bound_fraction,"
           "actual_parallel_bound_fraction,moment_bound_fraction,double_debit_bound_fraction\n";

  std::size_t rejected = 0, signFailures = 0;
  Residuals worst;
  std::uint64_t sample = 0;
  constexpr std::size_t PerSetting = EventCount/4;
  for (const auto branch : {RC::Branch::AlongB,RC::Branch::AgainstB}) {
    const bool along = branch==RC::Branch::AlongB;
    const long double speed = (along ? 1 : -1)*fixture.waveSpeedMPerS;
    const auto orbit = IndependentOrbit(source,speed);
    for (const auto multiple : {1,2}) {
      auto options = StandardOptions(fixture);
      options.particleWeight *= multiple;
      const auto context = ValidContext(spectrum,branch,source,options);
      const long double a = options.particleWeight*orbit.gamma*orbit.speed*orbit.waveMomentum/2;
      // Cover a profile across the connected pitch interval. Anchoring the
      // wave reservoir away from the sampled states supplies both signs of
      // the jump without depleting during these fixed-length event audits.
      const double anchor = along ? options.upperWavePitch : options.lowerWavePitch;
      const auto direction = along ? "along-B" : "against-B";
      Residuals setting;
      std::size_t increment = 0, decrement = 0, invalid = 0;
      for (std::size_t i=0;i<PerSetting;++i,++sample) {
        const double pitch = 5.0/16.0+(3.0/8.0)*static_cast<double>(i)/(PerSetting-1);
        const auto start = FWE::MakeOneBinState(pitch,static_cast<double>(a*(anchor-pitch)));
        const auto prepared = FWE::PrepareFiniteWaveStep(context,start);
        const KeyedRandomStream random(result.seed,sample,IdentityPurpose,0);
        const auto event = FWE::AdvanceOneBin(context,start,FWE::OneBinClock{},random,FullEvent);
        if (prepared.status.code!=FWE::JumpCode::Ok ||
            event.status.code!=FWE::JumpCode::Ok || !event.jumped ||
            !AuditEvent(start,event,prepared,orbit,options.particleWeight,branch,&setting)) {
          ++invalid;
          continue;
        }
        if (event.event.exchange.particleEnergyChangeJ>0) ++increment;
        if (event.event.exchange.particleEnergyChangeJ<0) ++decrement;
      }
      rejected += invalid;
      signFailures += increment==0 || decrement==0 || increment+decrement+invalid!=PerSetting;
      worst.canonicalEnergy = std::max(worst.canonicalEnergy,setting.canonicalEnergy);
      worst.canonicalParallel = std::max(worst.canonicalParallel,setting.canonicalParallel);
      worst.encodedEnergy = std::max(worst.encodedEnergy,setting.encodedEnergy);
      worst.encodedParallel = std::max(worst.encodedParallel,setting.encodedParallel);
      worst.waveStorage = std::max(worst.waveStorage,setting.waveStorage);
      worst.actualEnergy = std::max(worst.actualEnergy,setting.actualEnergy);
      worst.actualParallel = std::max(worst.actualParallel,setting.actualParallel);
      worst.moments = std::max(worst.moments,setting.moments);
      worst.doubledDebit = std::min(worst.doubledDebit,setting.doubledDebit);
      table << direction << ',' << options.particleWeight << ',' << increment << ',' << decrement
            << ',' << invalid << ',' << setting.canonicalEnergy << ',' << setting.canonicalParallel
            << ',' << setting.encodedEnergy << ',' << setting.encodedParallel
            << ',' << setting.waveStorage << ',' << setting.actualEnergy << ',' << setting.actualParallel
            << ',' << setting.moments << ',' << setting.doubledDebit << '\n';
    }
  }
  Gate(result,"accepted_events",sample-rejected,EventCount,"==","count");
  Gate(result,"branch_weight_settings_missing_a_transfer_sign",signFailures,0,"==","count");
  Gate(result,"canonical_energy_bound_fraction",worst.canonicalEnergy,1,"<=","fraction");
  Gate(result,"canonical_parallel_bound_fraction",worst.canonicalParallel,1,"<=","fraction");
  Gate(result,"encoded_energy_bound_fraction",worst.encodedEnergy,1,"<=","fraction");
  Gate(result,"encoded_parallel_bound_fraction",worst.encodedParallel,1,"<=","fraction");
  Gate(result,"binary64_wave_storage_bound_fraction",worst.waveStorage,1,"<=","fraction");
  Gate(result,"actual_energy_bound_fraction",worst.actualEnergy,1,"<=","fraction");
  Gate(result,"actual_parallel_bound_fraction",worst.actualParallel,1,"<=","fraction");
  Gate(result,"generator_moment_bound_fraction",worst.moments,1,"<=","fraction");
  Gate(result,"double_weighted_debit_minimum_bound_fraction",worst.doubledDebit,1,">","fraction");
  CheckMagneticDebitAudit(result,spectrum,source,fixture);
  Publish(result,"FWE04_event_identities.csv",table);
  result.message = result.status==Status::Pass ?
      "represented energy and canonical pseudomomentum close on actual encoded states" :
      "one-bin event, ledger, or deliberate double-weight negative control failed";
  return result;
}

const char* StatusName(FWE::JumpCode status) {
  switch (status) {
    case FWE::JumpCode::Ok: return "Ok";
    case FWE::JumpCode::Absorbing: return "Absorbing";
    case FWE::JumpCode::Unresolved: return "Unresolved";
    case FWE::JumpCode::InvalidInput: return "InvalidInput";
    case FWE::JumpCode::Inactive: return "Inactive";
  }
  return "Unknown";
}

Result DepletionAndTypedFailures() {
  Result result = Verification(BoundaryPurpose);
  const auto fixture = Fixture::ApprovedOneBinFixture();
  const auto spectrum = Fixture::BuildSpectrum(fixture);
  const auto source = Fixture::MakeOrbitSource();
  const auto options = StandardOptions(fixture);
  const auto context = ValidContext(spectrum,RC::Branch::AlongB,source,options);
  auto table = Csv();
  table << "condition,expected_status,actual_status,invariant_pass\n";
  std::size_t checked = 0, failed = 0;
  const auto record = [&](const char* condition, FWE::JumpCode expected,
                          FWE::JumpCode actual, bool invariant) {
    ++checked;
    if (expected!=actual || !invariant) ++failed;
    table << condition << ',' << StatusName(expected) << ',' << StatusName(actual) << ','
          << (invariant ? 1 : 0) << '\n';
  };

  constexpr double startPitch = 0.5;
  const FWE::OneBinClock initialClock;
  const KeyedRandomStream keyed(result.seed,1,BoundaryPurpose,0);
  const auto saved = keyed.SaveState();
  const double positiveWave = spectrum.magneticEnergyJ[1][0];
  const auto ordinary = FWE::MakeOneBinState(startPitch,positiveWave);

  // With W=0 both fixed-wave operator terms vanish (D=W d, b=W b0).
  // The zero-bin state pauses the optical clock under the stimulated law.
  // Neither a waiting-depth nor a target draw may consume random history.
  const auto zero = FWE::MakeOneBinState(startPitch,0);
  const auto zeroRates = FWE::PrepareFiniteWaveStep(context,zero);
  const auto paused = FWE::AdvanceOneBin(context,zero,initialClock,keyed,FullEvent);
  record("empty-bin-rate",FWE::JumpCode::Absorbing,zeroRates.status.code,
         zeroRates.rates.minusPerS==0 && zeroRates.rates.plusPerS==0);
  record("empty-bin-pause",FWE::JumpCode::Absorbing,paused.status.code,
         !paused.jumped && SameStorage(paused.state,zero) &&
         SameClock(paused.clock,initialClock) && SameStream(paused.random,saved) &&
         SameStream(keyed.SaveState(),saved));

  // The armed clock last used Q=0.5 s^-1 at t=1 s. At t=2 s it has
  // residual tau=1.25-0.5*(2-1)=0.75. A zero-power cut through t=6 s
  // crosses its old deadline, so using that deadline or consuming a new
  // waiting-depth draw would alter a future realization.
  FWE::OneBinClock armed;
  armed.armed=true;
  armed.anchorTimeS=1;
  armed.nowS=2;
  armed.ratePerS=0.5L;
  armed.anchorOpticalDepth=1.25L;
  armed.deadlineS=3.5L;
  constexpr long double pauseCutoffS=6;
  for (const auto& clock : {initialClock,armed}) {
    const auto cut=FWE::AdvanceOneBin(context,zero,clock,keyed,pauseCutoffS);
    const long double residual=clock.armed?0.75L:0.0L;
    record(clock.armed?"armed-empty-bin-finite-cut":"unarmed-empty-bin-finite-cut",
        FWE::JumpCode::Absorbing,cut.status.code,
        !cut.jumped && SameStorage(cut.state,zero) && cut.clock.nowS==pauseCutoffS &&
        cut.clock.ratePerS==0 && cut.clock.armed==clock.armed &&
        cut.clock.deadlineS==FullEvent && FWE::ResidualOpticalDepth(cut.clock)==residual &&
        SameStream(cut.random,saved) && SameStream(keyed.SaveState(),saved));
  }

  // The dyadic offsets leave one neighbor at the full h and shorten the
  // draining neighbor by a known fraction. Reversing u reverses the drain,
  // so swapping h+ and h- cannot hide behind the direction of a test case.
  auto twoBranchSpectrum=spectrum;
  twoBranchSpectrum.magneticEnergyJ[3][0]=positiveWave;
  long double maximumUnequalMomentBoundFraction=0;
  for (const auto branch : {RC::Branch::AlongB,RC::Branch::AgainstB}) {
    const bool drainsPlus=branch==RC::Branch::AlongB;
    const auto branchContext=ValidContext(twoBranchSpectrum,branch,source,options);
    for (int quarter=1;quarter<=3;++quarter) {
      const double offset=quarter*PitchStep/4;
      const double root=drainsPlus?startPitch+offset:startPitch-offset;
      const auto state=FWE::MakeOneBinAnchoredState(branchContext,startPitch,root,0);
      const auto stencil=FWE::PrepareFiniteWaveStep(branchContext,state);
      const auto& drain=drainsPlus?stencil.plus:stencil.minus;
      const auto& fill=drainsPlus?stencil.minus:stencil.plus;
      const auto boundFraction=MomentBoundFraction(state,stencil);
      maximumUnequalMomentBoundFraction=std::max(maximumUnequalMomentBoundFraction,boundFraction);
      const std::string name=std::string(drainsPlus?"along-B":"against-B")+
          "-depletion-offset-"+std::to_string(quarter)+"-quarters";
      record(name.c_str(),FWE::JumpCode::Ok,stencil.status.code,
             drain.depletion && drain.state.wavePitch==root &&
             drain.state.magneticEnergyJ==0 &&
             fill.state.wavePitch==(drainsPlus?startPitch-PitchStep:startPitch+PitchStep) &&
             stencil.rates.plusPerS>0 && stencil.rates.minusPerS>0 && boundFraction<=1);
    }
  }
  Gate(result,"unequal_stencil_moment_bound_fraction",
       maximumUnequalMomentBoundFraction,1,"<=","fraction");

  // W=a(zeta_d-zeta) with zeta_d=zeta+h/2. The feasible forward target
  // lies exactly at depletion on an intentionally nonuniform stencil,
  // whereas the reverse target keeps the nominal step h. Verify both the
  // staged rate result and an accepted private event at the depletion node.
  const double depletionPitch = startPitch+PitchStep/2;
  const auto near = FWE::MakeOneBinAnchoredState(context,startPitch,depletionPitch,0);
  const auto asymmetric = FWE::PrepareFiniteWaveStep(context,near);
  record("nonuniform-depletion-target",FWE::JumpCode::Ok,asymmetric.status.code,
         asymmetric.plus.depletion && asymmetric.plus.state.wavePitch==depletionPitch &&
         asymmetric.plus.state.magneticEnergyJ==0 && asymmetric.minus.state.magneticEnergyJ>0 &&
         asymmetric.minus.state.wavePitch==startPitch-PitchStep &&
         asymmetric.rates.minusPerS>0 && asymmetric.rates.plusPerS>0);
  std::size_t depletionEvents = 0, acceptedWrongTarget = 0;
  constexpr std::uint64_t DepletionTrials = 32;
  for (std::uint64_t i=0;i<DepletionTrials;++i) {
    // Each keyed draw is a separate path, starting at identical W. This
    // exercises the event clock and target publication without conditioning
    // any trajectory by redrawing an unwanted mark.
    const KeyedRandomStream trial(result.seed,2+i,BoundaryPurpose,0);
    auto expectedStream = trial;
    const long double totalRate = asymmetric.rates.plusPerS+asymmetric.rates.minusPerS;
    const long double depth = -std::log(static_cast<long double>(expectedStream.UniformOpen01()));
    const bool selectsDepletion = expectedStream.UniformOpen01()<asymmetric.rates.plusPerS/totalRate;
    // The next waiting depth exists only after a nonabsorbing event. A
    // successful depleted step consumes precisely its wait and mark draws.
    if (!selectsDepletion) expectedStream.UniformOpen01();
    const auto attempt = FWE::AdvanceOneBin(context,near,initialClock,trial,FullEvent);
    if (attempt.status.code!=FWE::JumpCode::Ok || !attempt.jumped ||
        !SameStream(attempt.random,expectedStream.SaveState()) ||
        BoundFraction(attempt.clock.nowS-depth/totalRate,
                      64*std::numeric_limits<long double>::epsilon()*depth/totalRate)>1) {
      ++acceptedWrongTarget;
      continue;
    }
    if (selectsDepletion) {
      ++depletionEvents;
      if (!attempt.event.depletion || attempt.state.wavePitch!=depletionPitch ||
          attempt.state.magneticEnergyJ!=0 ||
          attempt.clock.armed || FWE::ResidualOpticalDepth(attempt.clock)!=0 ||
          attempt.event.actualMagneticChangeJ!=-static_cast<long double>(near.magneticEnergyJ))
        ++acceptedWrongTarget;
    } else if (attempt.state.wavePitch!=startPitch-PitchStep ||
               attempt.state.magneticEnergyJ<=near.magneticEnergyJ) {
      ++acceptedWrongTarget;
    }
  }
  Gate(result,"accepted_exact_zero_depletion_events",depletionEvents,0,">","count");
  Gate(result,"invalid_nonuniform_targets",acceptedWrongTarget,0,"==","count");

  const auto expectAdvance = [&](const char* condition, const FWE::OneBinContext& candidate,
                                 const FWE::OneBinState& start, long double cutoff,
                                 FWE::JumpCode expected) {
    const auto snapshot = start;
    const auto outcome = FWE::AdvanceOneBin(candidate,start,initialClock,keyed,cutoff);
    // A rejected proposal leaves the returned state and the externally
    // owned state identical to their inputs. Both RNG records must remain
    // the original keyed state because feasibility precedes any draw.
    record(condition,expected,outcome.status.code,
           !outcome.jumped && !outcome.status.message.empty() &&
           SameStorage(start,snapshot) && SameStorage(outcome.state,snapshot) &&
           SameClock(outcome.clock,initialClock) && SameStream(outcome.random,saved) &&
           SameStream(keyed.SaveState(),saved));
  };
  expectAdvance("non-finite-magnetic-energy",context,
                FWE::MakeOneBinState(startPitch,std::numeric_limits<double>::infinity()),
                FullEvent,FWE::JumpCode::InvalidInput);
  expectAdvance("non-finite-pitch",context,
                FWE::MakeOneBinState(std::numeric_limits<double>::quiet_NaN(),positiveWave),
                FullEvent,FWE::JumpCode::InvalidInput);
  expectAdvance("non-finite-clock-cutoff",context,ordinary,
                std::numeric_limits<long double>::quiet_NaN(),FWE::JumpCode::InvalidInput);
  expectAdvance("negative-magnetic-energy",context,FWE::MakeOneBinState(startPitch,-positiveWave),
                FullEvent,FWE::JumpCode::InvalidInput);
  expectAdvance("pitch-outside-connected-support",context,FWE::MakeOneBinState(0.2,positiveWave),
                FullEvent,FWE::JumpCode::InvalidInput);

  auto subUlpOptions = options;
  subUlpOptions.maximumPitchStep = static_cast<double>(UnitRoundoff/8);
  const auto subUlpContext = ValidContext(spectrum,RC::Branch::AlongB,source,subUlpOptions);
  // At zeta=1/2, both requested target displacements lie below half an
  // ulp; a moment calculation cannot invent a nonzero stored pitch step.
  expectAdvance("unrepresentable-pitch-target",subUlpContext,ordinary,FullEvent,
                FWE::JumpCode::Unresolved);

  auto tinyWeight = options;
  tinyWeight.particleWeight *= static_cast<double>(UnitRoundoff*UnitRoundoff);
  const auto tinyWeightContext = ValidContext(spectrum,RC::Branch::AlongB,source,tinyWeight);
  // This deliberately unresolved numerical control keeps ordinary W and
  // a finite nonzero h. The canonical |a h| is positive but much smaller
  // than one ulp of the binary64 bin, so the requested debit would disappear.
  const double adjacentWave = std::nextafter(positiveWave,0.0);
  const auto expectedDebit = std::fabs(tinyWeightContext.constraintJ)*PitchStep;
  Gate(result,"lost_wave_debit_is_below_half_storage_ulp",
       expectedDebit/(static_cast<long double>(positiveWave)-adjacentWave),0.5L,"<=","fraction");
  expectAdvance("lost-binary64-wave-transfer",tinyWeightContext,ordinary,FullEvent,
                FWE::JumpCode::Unresolved);

  auto stiff = options;
  stiff.upperWavePitch = 0.99;
  stiff.maximumPitchStep = 0.25;
  stiff.maximumHalvings = 0;
  const auto stiffContext = ValidContext(spectrum,RC::Branch::AlongB,source,stiff);
  // At zeta=0.95, beta=b/D=-2 zeta/(1-zeta^2)-1/zeta. For the interior
  // reverse length h- = 1/4, 2+beta h- is strictly negative, which makes
  // q+ negative before a prospective step refinement. The 0-halving
  // contract must report Unresolved and retain all event history.
  constexpr double stiffPitch = 0.95;
  const auto stiffState = FWE::MakeOneBinState(stiffPitch,positiveWave);
  const long double beta = -2.0L*stiffPitch/(1.0L-stiffPitch*stiffPitch)-1.0L/stiffPitch;
  Gate(result,"negative_rate_control_dimensionless_numerator",2+beta*stiff.maximumPitchStep,
       0,"<=","dimensionless");
  expectAdvance("negative-rate-no-prospective-halvings",stiffContext,stiffState,FullEvent,
                FWE::JumpCode::Unresolved);
  stiff.maximumHalvings = 8;
  const auto refiningContext = ValidContext(spectrum,RC::Branch::AlongB,source,stiff);
  const auto refined = FWE::PrepareFiniteWaveStep(refiningContext,stiffState);
  record("prospective-halving-repairs-generator",FWE::JumpCode::Ok,refined.status.code,
         refined.rates.minusPerS>=0 && refined.rates.plusPerS>=0 &&
         stiffPitch-refined.minus.state.wavePitch<stiff.maximumPitchStep &&
         SameStream(keyed.SaveState(),saved));

  const auto expectBadContext = [&](const char* condition, const RC::Spectrum& bins,
                                    const FWE::OneBinOptions& invalid) {
    const auto rejected = FWE::PrepareOneBin(bins,RC::Branch::AlongB,source,invalid);
    record(condition,FWE::JumpCode::InvalidInput,rejected.status.code,
           !rejected.context.ready && !rejected.status.message.empty() &&
           SameStream(keyed.SaveState(),saved));
  };
  auto invalid = options;
  invalid.particleWeight = 0;
  expectBadContext("zero-particle-weight",spectrum,invalid);
  invalid.particleWeight = -1;
  expectBadContext("negative-particle-weight",spectrum,invalid);
  invalid.particleWeight = std::numeric_limits<double>::infinity();
  expectBadContext("non-finite-weight",spectrum,invalid);

  // A positive proton at positive zeta can see the right handed branch.
  // Supply a positive left bin as well to isolate a wrong helicity from
  // a coincidental zero-power failure.
  auto bothHelicities = spectrum;
  bothHelicities.magneticEnergyJ[0][0] = positiveWave;
  invalid = options;
  invalid.helicity = RC::Helicity::Left;
  expectBadContext("wrong-helicity-in-occupied-bin",bothHelicities,invalid);
  invalid = options;
  invalid.bin = 1;
  expectBadContext("bin-index-out-of-range",spectrum,invalid);
  auto additionalBin = spectrum;
  additionalBin.kEdgesPerM.push_back(2*additionalBin.kEdgesPerM.back());
  for (auto& branch : additionalBin.magneticEnergyJ) branch.push_back(positiveWave);
  expectBadContext("wrong-resonant-bin-with-valid-index",additionalBin,invalid);

  // Introduce a positive-width gap between two populated bins. With the
  // physical k_res=k_star/|zeta| mapping, zeta in (1/4,1/2) lies in the
  // middle bin [2 k_star,4 k_star]. A stopped aperture wholly within that
  // zero-power region must fail despite the populated neighbors.
  const double kStar = spectrum.kEdgesPerM.front();
  auto gap = spectrum;
  gap.kEdgesPerM = {kStar,2*kStar,4*kStar,8*kStar};
  for (auto& branch : gap.magneticEnergyJ) branch = {0,0,0};
  gap.magneticEnergyJ[1] = {positiveWave,0,positiveWave};
  invalid.lowerWavePitch = 0.3125;
  invalid.upperWavePitch = 0.4375;
  expectBadContext("positive-width-zero-power-gap",gap,invalid);
  invalid = options;
  invalid.lowerWavePitch = -0.25;
  invalid.upperWavePitch = 0.25;
  expectBadContext("finite-band-ninety-degree-gap",spectrum,invalid);

  Gate(result,"depletion_and_failure_checks",checked,20+2+2*3,"==","count");
  Gate(result,"incorrect_depletion_or_typed_failure_checks",failed,0,"==","count");
  Publish(result,"FWE08_boundary_failures.csv",table);
  result.message = result.status==Status::Pass ?
      "exact depletion and typed failures preserve the declared stochastic state" :
      "depletion feasibility, generator refinement, or typed failure audit failed";
  return result;
}

Descriptor IdentityDescriptor(const char* id, const char* name,
                              const char* description, TestCallback callback) {
  Descriptor descriptor;
  descriptor.id = id;
  descriptor.name = name;
  descriptor.group = "FWE";
  descriptor.description = description;
  descriptor.initialization = InitializationLevel::None;
  descriptor.supportedBuildModes = "standalone C++11 and linked AMPS MPI callbacks";
  descriptor.runtime = RuntimeClass::Routine;
  descriptor.seedPolicy = "TestSeed schema1; independently keyed event audit";
  descriptor.seedCapability = SeedCapability::Context;
  descriptor.repeatSupported = true;
  descriptor.stateIsolation = "private one-bin proposals and rank-local evidence";
  descriptor.tags = {"finite-wave-energy","controlled-verification"};
  descriptor.callback = callback;
  return descriptor;
}
} // namespace

std::vector<Descriptor> FiniteWaveIdentityDescriptors() {
  return {
    IdentityDescriptor("FWE04","One-bin encoded event identities",
        "Audit represented energy, canonical pseudomomentum, feasible rates, and a double-weighted debit control.",
        PerEventIdentities),
    IdentityDescriptor("FWE08","One-bin depletion and typed failures",
        "Check exact nonuniform depletion, zero hazards, and unchanged states on invalid or unresolved proposals.",
        DepletionAndTypedFailures)
  };
}
} }
