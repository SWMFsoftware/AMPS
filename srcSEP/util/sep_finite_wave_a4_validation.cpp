#include "sep_finite_wave_a4_validation.h"
#include "sep_finite_wave_a4_engine.h"
#include "sep_finite_wave_a4_frozen.h"
#include "sep_finite_wave_a4_w1_frozen.h"
#include "sep_finite_wave_jump_validation.h"
#include "src/general/input/amps_input_digest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#ifdef SRCSEP_FWE22_SOURCE_WORKERS
#include <future>
#endif
#include <iomanip>
#include <iterator>
#include <limits>
#include <locale>
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>

#ifndef SRCSEP_FWE_W1_SOURCE_DIR
#define SRCSEP_FWE_W1_SOURCE_DIR "srcSEP/validation/physics"
#endif

namespace SEP { namespace Testing {
namespace {

namespace FWE = Validation::FiniteWaveEnergy;
namespace A4 = FWE::A4;
namespace Ref = FWE::A4Reference;
namespace RC = Transport::ResonantCollision;
namespace Fixture = FiniteWaveFixture;
using FWE::JumpCode;
using A4::Mark;

constexpr long double Light = 299792458.0L;
constexpr long double Pi = 3.141592653589793238462643383279502884L;
constexpr long double Eps = std::numeric_limits<double>::epsilon();
constexpr long double RateTolerance = 128*Eps;
constexpr long double FullEvent = std::numeric_limits<long double>::infinity();
constexpr double PitchStep = 1.0/32;
constexpr double Weight = 1e6;
constexpr unsigned Paths = 65536;
constexpr unsigned EventLimit = 131072;
constexpr std::uint64_t DefaultSeed = 20261129;
constexpr std::uint64_t ReplicaDomain = UINT64_C(0x4657454134524550);
std::ostringstream Evidence() {
  std::ostringstream table;
  table.imbue(std::locale::classic());
  table << std::setprecision(std::numeric_limits<long double>::max_digits10);
  return table;
}

void Publish(Result& result, const char* name, const std::ostringstream& table) {
  // Each MPI rank and repeated invocation owns its own evidence directory.
  // Rename a complete temporary file so a failed write cannot masquerade as
  // a short valid science record.
  const auto& directory = GetExecutionContext().artifactDirectory;
  if (directory.empty()) throw std::runtime_error("missing A4 artifact directory");
  const std::string path = directory + "/" + name, temporary = path + ".tmp";
  std::ofstream stream(temporary);
  stream << table.str();
  stream.close();
  if (!stream || std::rename(temporary.c_str(), path.c_str()) != 0)
    throw std::runtime_error("cannot publish A4 artifact " + path);
  result.artifacts.push_back(path);
}

Result StartResult(const char* text, std::uint64_t purpose) {
  Result r;
  r.status = Status::Pass;
  r.message = text;
  r.hasSeed = true;
  r.seed = TestSeed(DefaultSeed, purpose);
  r.configuration = {"evidence=private-four-spectrum-cell",
                     "time=plasma-frame-seconds", "wave=magnetic-joules",
                     "pitch=cosine in the selected wave frame"};
  return r;
}

void Fail(Result& r, const std::string& reason) {
  if (r.status == Status::Error) return;
  if (r.status == Status::Pass) r.message = reason;
  r.status = Status::Fail;
}

void FixtureError(Result& r, const std::string& reason) {
  if (r.status == Status::Error) return;
  r.status = Status::Error;
  r.message = reason;
}

void Bound(Result& r, const std::string& name, long double value,
           long double limit, const char* unit) {
  // Keep an unrepresentable metric visibly outside its criterion. JSON cannot
  // encode NaN or infinity, which would also hide the detecting assertion.
  const auto stored = std::isfinite(value) && std::fabs(value) < std::numeric_limits<double>::max()
      ? static_cast<double>(value) : std::numeric_limits<double>::max();
  r.metrics.emplace_back(name, stored, static_cast<double>(limit), "<=", unit);
  if (!std::isfinite(value) || value > limit) Fail(r, "A4 acceptance failed: " + name);
}

void Check(Result& r, const std::string& name, bool value) {
  Bound(r, name, value ? 0 : 1, 0, "1");
}

long double RelativeError(long double actual, long double expected) {
  if (!std::isfinite(actual) || !std::isfinite(expected)) return FullEvent;
  return expected == 0 ? (actual == 0 ? 0 : FullEvent) : std::fabs((actual-expected)/expected);
}

std::size_t BranchIndex(RC::Branch branch) {
  return static_cast<std::size_t>(branch);
}

std::size_t Offset(RC::Branch branch, RC::Helicity helicity) {
  return 2*BranchIndex(branch) + static_cast<std::size_t>(helicity);
}

RC::Branch Branch(std::size_t i) {
  return i == 0 ? RC::Branch::AlongB : RC::Branch::AgainstB;
}

long double Energy(const RC::Particle& particle) {
  // E=c sqrt((mc)^2 + p_parallel^2 + p_perp^2) [J]. Keeping the
  // momenta in SI avoids cancellation against kinetic energy near rest.
  return Light*std::hypot(particle.massKg*Light,
       std::hypot(static_cast<long double>(particle.parallelMomentumKgMPerS),
                  static_cast<long double>(particle.perpendicularMomentumKgMPerS)));
}

long double StoredEnergyChange(const RC::Particle& before,const RC::Particle& after) {
  // E_after-E_before = c^2 (p_after^2-p_before^2)/(E_after+E_before).
  // Factor each squared difference rather than subtract two rest-energy
  // sized values. This is independent of the engine's ledger reduction.
  const long double p=before.parallelMomentumKgMPerS,q=before.perpendicularMomentumKgMPerS;
  const long double pn=after.parallelMomentumKgMPerS,qn=after.perpendicularMomentumKgMPerS;
  return Light*Light*((pn-p)*(pn+p)+(qn-q)*(qn+q))/(Energy(after)+Energy(before));
}

RC::Orbit IndependentOrbit(const RC::Spectrum& spectrum, RC::Branch branch,
                           const RC::Particle& particle) {
  // Eq. (2.1), with direct Lorentz arithmetic independent of RC PrepareOrbit.
  // C=E-u*p_parallel, E'=Gamma*C, p'_parallel=Gamma*(p_parallel-u E/c^2),
  // and the boost leaves p_perp unchanged. Narrowing produces the same
  // represented data types used by the production chart without using it.
  RC::Orbit result;
  const long double u = spectrum.alfvenSpeedMPerS*(branch == RC::Branch::AlongB ? 1.0L : -1.0L);
  const long double ratio = u/Light;
  const long double gamma = 1/std::sqrt((1-ratio)*(1+ratio));
  const long double e = Energy(particle);
  const long double invariant = e-u*particle.parallelMomentumKgMPerS;
  const long double pp = gamma*(particle.parallelMomentumKgMPerS-u*e/(Light*Light));
  const long double p = std::hypot(pp, static_cast<long double>(particle.perpendicularMomentumKgMPerS));
  result.branch = branch;
  result.massKg = particle.massKg;
  result.chargeC = particle.chargeC;
  result.waveSpeedMPerS = static_cast<double>(u);
  result.waveGamma = static_cast<double>(gamma);
  result.energyInWaveFrameJ = static_cast<double>(gamma*invariant);
  result.momentumInWaveFrameKgMPerS = static_cast<double>(p);
  result.initialWavePitch = static_cast<double>(pp/p);
  result.invariantJ = static_cast<double>(invariant);
  return result;
}

long double Constraint(const RC::Orbit& orbit, double weight) {
  // Signed magnetic-energy exchange a=w Gamma u p'/2 [J per cosine].
  // The weight is applied once and the factor 1/2 converts total wave
  // energy into its magnetic half. Keep the product in working precision.
  return (static_cast<long double>(weight)/2)*orbit.waveGamma
      *orbit.waveSpeedMPerS*orbit.momentumInWaveFrameKgMPerS;
}

double ResonanceScale(const RC::Spectrum& spectrum, const RC::Orbit& orbit) {
  return std::fabs(orbit.chargeC)*spectrum.meanMagneticFieldT*orbit.waveGamma
      /orbit.momentumInWaveFrameKgMPerS; // k*=|q|B Gamma/p' [1/m].
}

RC::Orbit FixtureOrbit(const RC::Spectrum& spectrum, RC::Branch branch,
                       const RC::Particle& particle) {
  // The fixture uses the actual pinned RC chart for exact represented edges
  // and quanta. The independent finite-state and rate expectations are
  // derived separately, never by storing this routine's resulting rates.
  const auto orbit = RC::PrepareOrbit(spectrum, branch, particle);
  if (!orbit.status.ok()) throw std::runtime_error("invalid A4 fixture orbit: "+orbit.status.message);
  return orbit.orbit;
}

RC::Particle OnOrbit(const RC::Orbit& orbit, double pitch) {
  const auto particle = RC::ToPlasmaFrame(orbit, pitch);
  if (!particle.status.ok()) throw std::runtime_error("invalid A4 pinned fixture: "+particle.status.message);
  return particle.particle;
}

struct Study {
  A4::Config config;
  std::vector<A4::ParticleInput> input;
  RC::Orbit plus, minus;
};

Study Background(std::uint64_t seed) {
  Study result;
  result.config.seed = seed;
  result.config.spectrum = Fixture::BuildSpectrum(Fixture::ApprovedOneBinFixture());
  result.config.spectrum.identity = "FWE:A4:shared-wave-private-cell";
  const auto source = Fixture::MakeOrbitSource();
  result.plus = FixtureOrbit(result.config.spectrum, RC::Branch::AlongB, source);
  result.minus = FixtureOrbit(result.config.spectrum, RC::Branch::AgainstB, source);
  return result;
}

void SetEdges(Study& study, const std::vector<double>& edges) {
  study.config.spectrum.kEdgesPerM = edges;
  for (auto& bins : study.config.spectrum.magneticEnergyJ) bins.assign(edges.size()-1, 0);
  for (auto& bins : study.config.budgets) bins.assign(edges.size()-1, A4::Budget{});
}

void SetBudget(Study& study, RC::Branch branch, RC::Helicity helicity, std::size_t bin,
               long double hi, long double lo = 0, long double error = 0) {
  const auto offset = Offset(branch, helicity);
  auto& amount = study.config.budgets[offset][bin];
  amount.hiJ = hi;
  amount.loJ = lo;
  amount.errorJ = error;
  // Regular fixture values can be projected in long double. The midpoint
  // regression declares its exact binary64 result separately.
  study.config.spectrum.magneticEnergyJ[offset][bin] = static_cast<double>(hi+lo);
}

A4::ParticleInput Input(std::uint64_t key, double weight = Weight) {
  A4::ParticleInput result;
  result.key = key;
  result.particle = Fixture::MakeOrbitSource();
  result.weight = weight;
  result.maximumPitchStep = PitchStep;
  result.enabled = {{true, true}};
  return result;
}

void Pin(A4::ParticleInput& input, RC::Branch branch, double pitch) {
  // Keep the initial orbit sourced by the common plasma-frame state and ask
  // the engine to land on a declared exact mesh node within that orbit.
  input.usePinnedStart = true;
  input.pinnedBranch = branch;
  input.pinnedWavePitch = pitch;
}

Study G1(std::uint64_t seed, unsigned particles, bool w1 = false) {
  auto result = Background(seed);
  const auto kstar = ResonanceScale(result.config.spectrum,result.plus);
  SetEdges(result, {kstar,8*kstar});
  const auto quantum = Constraint(result.plus,Weight)*PitchStep;
  const unsigned initial=w1 ? 4 : 4*particles;
  const long double hi=initial*quantum;
  const long double lo=std::fma(quantum,initial,-hi);
  // N=3 starts at 12 quanta. Unlike 4 or 8, multiplication by 12
  // can round in long double, so retain the exact product's low part.
  SetBudget(result,RC::Branch::AlongB,RC::Helicity::Right,0,hi,lo);
  const auto weight = w1 ? Weight/particles : Weight;
  for (unsigned i=0; i<particles; ++i) {
    auto p = Input(i+1, weight);
    p.enabled[1] = false;
    Pin(p,RC::Branch::AlongB,.5);
    p.stops[0].lowerStops = true;
    p.stops[0].upperStops = true;
    p.stops[0].lowerWavePitch = .25;
    p.stops[0].upperWavePitch = .75;
    result.input.push_back(p);
  }
  return result;
}

Study TreeStudy(std::uint64_t seed, unsigned particles, double upperFactor = 16,
                bool bothHelicities = false, long double quantumCount = 8) {
  auto result = Background(seed);
  const auto kPlus = ResonanceScale(result.config.spectrum,result.plus);
  const auto kMinus = ResonanceScale(result.config.spectrum,result.minus);
  SetEdges(result,{std::min(kPlus,kMinus)/2,upperFactor*std::max(kPlus,kMinus)});
  for (const auto& orbit : {result.plus,result.minus}) {
    const auto wave = quantumCount*std::fabs(Constraint(orbit,Weight))*PitchStep;
    SetBudget(result,orbit.branch,RC::Helicity::Right,0,wave);
    if (bothHelicities) SetBudget(result,orbit.branch,RC::Helicity::Left,0,wave);
  }
  for (unsigned i=0; i<particles; ++i) result.input.push_back(Input(i+1));
  return result;
}

Study EdgeStudy(std::uint64_t seed, bool weak = false) {
  auto result = Background(seed);
  const auto kPlus = ResonanceScale(result.config.spectrum,result.plus);
  const auto kMinus = ResonanceScale(result.config.spectrum,result.minus);
  SetEdges(result,{std::min(kPlus,kMinus)/2,4*kPlus,64*std::max(kPlus,kMinus)});
  const auto edge = RC::MapResonancePitchInterval(result.config.spectrum,
       result.plus,RC::Helicity::Right,0);
  if (!edge.status.ok()) throw std::runtime_error("missing F-edge canonical node");
  const auto bMinus = FixtureOrbit(result.config.spectrum,RC::Branch::AgainstB,
                                  OnOrbit(result.plus,edge.lowerWavePitch));
  const auto plusQuantum = Constraint(result.plus,Weight)*PitchStep;
  const auto minusQuantum = std::fabs(Constraint(bMinus,Weight))*PitchStep;
  const auto plus = RC::Branch::AlongB, minus = RC::Branch::AgainstB;
  const auto h = RC::Helicity::Right;
  SetBudget(result,plus,h,0,8*plusQuantum);
  SetBudget(result,plus,h,1,weak ? plusQuantum : 2*plusQuantum,weak ? 1e-26L : 0);
  SetBudget(result,minus,h,0,8*minusQuantum);
  SetBudget(result,minus,h,1,2*minusQuantum);
  auto a = Input(1), b = Input(2);
  Pin(a,plus,.1875);
  a.stops[0].upperStops = true;
  a.stops[0].upperWavePitch = .21875;
  Pin(b,plus,edge.lowerWavePitch);
  result.input = {a,b};
  return result;
}

Study EqualTotalStudy(std::uint64_t seed) {
  auto result = Background(seed);
  const auto k = ResonanceScale(result.config.spectrum,result.plus);
  // A4.8a freezes the represented k*/weight/pitch multipliers. Form
  // W_+ = a h times the frozen quanta on the pinned orbit and W_-
  // from the same represented amount so the fixture has a visible debit.
  SetEdges(result,{Ref::FUlpEdges[0]*k,Ref::FUlpEdges[1]*k,Ref::FUlpEdges[2]*k});
  const auto w = Ref::FUlpPlusQuanta*Constraint(result.plus,Weight)*PitchStep;
  SetBudget(result,RC::Branch::AlongB,RC::Helicity::Right,1,w);
  SetBudget(result,RC::Branch::AgainstB,RC::Helicity::Right,0,w*Ref::FUlpMinusToPlus);
  auto a = Input(1,Ref::FUlpWeights[0]), c = Input(2,Ref::FUlpWeights[1]);
  Pin(a,RC::Branch::AlongB,Ref::FUlpPitches[0]);
  Pin(c,RC::Branch::AlongB,Ref::FUlpPitches[1]);
  result.input = {a,c};
  return result;
}

std::array<long double,2> DiffusionDrift(const RC::Spectrum& spectrum,
        const RC::Orbit& orbit, double pitch, double energy, std::size_t bin) {
  // Independent A2/A3 coefficients in wave pitch and plasma time:
  // J=Gamma^2 p'(E'+u p' zeta)/c^2; D=A0 W f/J, b=A0 W f'/J.
  // The orbit derivative of W is deliberately absent from b.
  const long double z = pitch, p = orbit.momentumInWaveFrameKgMPerS;
  const long double gamma = orbit.waveGamma;
  const long double jacobian = gamma*gamma*p*(orbit.energyInWaveFrameJ
      +orbit.waveSpeedMPerS*p*z)/(Light*Light);
  const long double dk = static_cast<long double>(spectrum.kEdgesPerM[bin+1])
      -spectrum.kEdgesPerM[bin];
  const long double q = orbit.chargeC;
  const long double a0 = Pi*spectrum.vacuumPermeabilityHPerM*q*q/(spectrum.volumeM3*dk);
  const long double f = (1-z)*(1+z)/std::fabs(z);
  const long double df = -std::copysign(1.0L,z)*(1+z*z)/(z*z);
  return {{energy*a0*f/jacobian,energy*a0*df/jacobian}};
}

std::array<long double,2> StencilRates(const std::array<long double,2>& minus,
    const std::array<long double,2>& plus,long double hMinus,long double hPlus) {
  // The two independent one-sided numerators are A3 eq. (4.1):
  // q_-=(2D_- - b_- h_+)/(h_-(h_-+h_+)) and analogously for q_+.
  // Setting the absent distance to zero gives q_in=2 D_in/h_in^2.
  const auto width = hMinus+hPlus;
  return {{hMinus>0 ? (2*minus[0]-minus[1]*hPlus)/(hMinus*width) : 0,
           hPlus>0 ? (2*plus[0]+plus[1]*hMinus)/(hPlus*width) : 0}};
}

std::uint64_t ReplicaSeed(std::uint64_t seed, unsigned replica) {
  // The engine keys separate particles and events inside this replica.
  // Derive an independent cell key for each replica without worker/rank state.
  Transport::KeyedRandomStream stream(seed,replica,ReplicaDomain,0);
  return stream.SaveState().keyIdentity;
}

bool Initialize(Result& r, const Study& study, A4::Cell& cell) {
  const auto outcome = A4::Initialize(study.config, study.input, &cell);
  if (!outcome.status.ok()) {
    FixtureError(r, "A4 initialization rejected the declared fixture at stage "
        +std::to_string(static_cast<unsigned>(outcome.stage))+", particle "
        +std::to_string(outcome.particleKey)+": "+outcome.status.message);
    return false;
  }
  return true;
}

bool Accepted(Result& r, const A4::Outcome& outcome, const char* operation) {
  if (outcome.status.ok()) return true;
  Fail(r, std::string(operation)+": "+outcome.status.message);
  return false;
}

struct RateAudit {
  long double relative = 0;
  long double moment = 0;
};

RateAudit AuditRates(const A4::Cell& cell, const A4::ParticleState& particle,
                    std::size_t branchIndex, const RC::Orbit& oracleOrbit) {
  // Test-side one-sided coefficients come from the spectrum and the Lorentz
  // equation. The actual bin map and feasible targets are audited separately
  // in the F-edge/F-gap fixtures and the frozen event-tree state comparisons.
  const auto& branch = particle.branches[branchIndex];
  const auto rateIndex = 2*branchIndex;
  RateAudit error;
  if (branch.activity != A4::BranchActivity::Active) {
    error.relative = std::max(RelativeError(particle.ratesPerS[rateIndex],0),
                             RelativeError(particle.ratesPerS[rateIndex+1],0));
    return error;
  }

  const auto& step = branch.prepared;
  const auto array = Offset(Branch(branchIndex),branch.helicity);
  const auto& bins = cell.spectrum.magneticEnergyJ[array];
  const auto coefficients = [&](std::size_t bin) {
    return bin < bins.size() ? DiffusionDrift(cell.spectrum,oracleOrbit,branch.wavePitch,bins[bin],bin)
                            : std::array<long double,2>{{0,0}};
  };
  const auto dm = coefficients(step.minusReadBin);
  const auto dp = coefficients(step.plusReadBin);
  const long double hm = step.rates.minusPerS > 0
      ? static_cast<long double>(branch.wavePitch)-step.minus.state.wavePitch : 0;
  const long double hp = step.rates.plusPerS > 0
      ? static_cast<long double>(step.plus.state.wavePitch)-branch.wavePitch : 0;
  const auto rates = StencilRates(dm,dp,hm,hp);
  for (std::size_t i=0; i<rates.size(); ++i) {
    error.relative = std::max(error.relative,RelativeError(particle.ratesPerS[rateIndex+i],rates[i]));
  }
  // Recover the exact discrete pitch moments M1=sum q dz and M2=sum q dz^2
  // from the independent interface coefficients. Contracting with the
  // affine chart vectors gives (dP,dE)=(Gamma p',u Gamma p') dz (eq. 3.1).
  const auto mFirst = hp == 0 ? -2*dm[0]/hm : hm == 0 ? 2*dp[0]/hp
      : (2*(dp[0]-dm[0])+dp[1]*hm+dm[1]*hp)/(hm+hp);
  const auto mSecond = hp == 0 ? 2*dm[0] : hm == 0 ? 2*dp[0]
      : ((2*dp[0]+dp[1]*hm)*hp+(2*dm[0]-dm[1]*hp)*hm)/(hm+hp);
  const long double pScale = static_cast<long double>(oracleOrbit.waveGamma)
      *oracleOrbit.momentumInWaveFrameKgMPerS;
  const long double u = oracleOrbit.waveSpeedMPerS;
  const auto moment = [&](const FWE::OneBinTarget& t, long double q) {
    if (q == 0) return std::array<long double,5>{};
    const auto dp = t.canonicalParallelMomentumChangeKgMPerS/particle.input.weight;
    const auto de = t.canonicalEnergyChangeJ/particle.input.weight;
    return std::array<long double,5>{{q*dp,q*dp*dp,q*de,q*de*de,q*dp*de}};
  };
  const auto left = moment(step.minus,particle.ratesPerS[rateIndex]);
  const auto right = moment(step.plus,particle.ratesPerS[rateIndex+1]);
  const std::array<long double,5> expected{{pScale*mFirst,pScale*pScale*mSecond,
      u*pScale*mFirst,u*u*pScale*pScale*mSecond,u*pScale*pScale*mSecond}};
  for (std::size_t i=0; i<expected.size(); ++i) {
    // Normalize by the magnitudes of the two terms to avoid a spurious
    // singularity in signed moments at an exactly symmetric interface.
    const auto scale = std::max(std::fabs(expected[i]),std::fabs(left[i])+std::fabs(right[i]));
    if (scale > 0)
      error.moment = std::max(error.moment,std::fabs(left[i]+right[i]-expected[i])/scale);
  }
  return error;
}

struct StoredTransfer {
  long double energy = 0;
  long double momentum = 0;
  std::array<long double,2> budget{{0,0}};
  std::array<long double,2> projected{{0,0}};
};

StoredTransfer MeasureTransfer(const A4::Cell& before,const A4::Cell& after,
                               const A4::ParticleState& old,const A4::ParticleState& current) {
  StoredTransfer change;
  change.energy=old.input.weight*StoredEnergyChange(old.particle,current.particle);
  change.momentum=old.input.weight*(static_cast<long double>(current.particle.parallelMomentumKgMPerS)
                                      -old.particle.parallelMomentumKgMPerS);
  for (std::size_t a=0;a<before.budgets.size();++a) {
    for (std::size_t bin=0;bin<before.budgets[a].size();++bin) {
      const auto& left=before.budgets[a][bin];
      const auto& right=after.budgets[a][bin];
      // Subtract high components before adding the tails. Forming each
      // budget as hi+lo first loses some transfers at a large anchor.
      change.budget[a/2]+=(static_cast<long double>(right.hiJ)-left.hiJ)
                          +(right.loJ-left.loJ);
      change.projected[a/2]+=static_cast<long double>(after.spectrum.magneticEnergyJ[a][bin])
                             -before.spectrum.magneticEnergyJ[a][bin];
    }
  }
  return change;
}

struct TransferTolerance {
  long double energy;
  long double momentum;
};

TransferTolerance EventTolerance(const A4::Cell& before,const A4::Cell& after,
                                 const A4::Outcome& event,const A4::ParticleState& old,
                                 const A4::ParticleState& current) {
  const auto branch=BranchIndex(event.branch);
  const auto& chart=old.branches[branch];
  const auto& orbit=chart.orbit;
  const long double speed=std::fabs(orbit.waveSpeedMPerS);
  const long double weight=old.input.weight;
  const long double p=orbit.momentumInWaveFrameKgMPerS;
  const long double boost=orbit.waveGamma*(p+speed*orbit.energyInWaveFrameJ/(Light*Light));

  // Propagate binary64 operand rounding into the independently recovered
  // energy difference c^2 Delta(p^2)/(E1+E0) and into w Delta p_parallel.
  const long double parallel=std::fabs(old.particle.parallelMomentumKgMPerS)
      +std::fabs(current.particle.parallelMomentumKgMPerS)+boost;
  const long double perpendicular=std::fabs(old.particle.perpendicularMomentumKgMPerS)
      +std::fabs(current.particle.perpendicularMomentumKgMPerS)+p;
  const long double particleEnergy=64*Eps*weight*Light*Light*(parallel*boost+perpendicular*p)
      /(Energy(old.particle)+Energy(current.particle));
  const long double particleMomentum=64*Eps*weight*boost;

  // Two stores round W; its authoritative expansion adds the certified
  // errors of both endpoints. A drained bin can also spend at most one
  // half-pitch cell of work, |w u Gamma p'/2| max(adjacent dzeta)/2.
  long double magnetic=0;
  for (std::size_t a=0;a<before.budgets.size();++a) {
    for (std::size_t bin=0;bin<before.budgets[a].size();++bin) {
      const auto& left=before.budgets[a][bin];
      const auto& right=after.budgets[a][bin];
      if (left.hiJ==right.hiJ && left.loJ==right.loJ && left.errorJ==right.errorJ) continue;
      magnetic+=Eps*(static_cast<long double>(left.hiJ)+right.hiJ)+left.errorJ+right.errorJ;
      if (right.hiJ==0 && right.loJ==0) {
        const double z=current.branches[branch].wavePitch;
        const long double adjacent=std::max(
            static_cast<long double>(std::nextafter(z,1.0))-z,
            static_cast<long double>(z)-std::nextafter(z,-1.0));
        magnetic+=std::fabs(Constraint(orbit,weight))*adjacent/2;
      }
    }
  }
  return {particleEnergy+2*magnetic,particleMomentum+2*magnetic/speed};
}

long double AuditLedger(const A4::Cell& before,const A4::Cell& after,
                        const StoredTransfer& change,const TransferTolerance& tolerance) {
  // Eqs. (2.5) and (2.6) with separately measured particle and wave changes.
  // Score both budget representations without reading the engine's
  // residuals or acceptance bounds. Also audit the recorded transfer and
  // the background impulse against the measured change of the cell.
  long double largest=0;
  const auto score=[&](long double residual,long double bound) {
    const auto ratio=!std::isfinite(residual) || !std::isfinite(bound) || bound<0
        ? FullEvent : bound>0 ? std::fabs(residual)/bound : residual==0 ? 0 : FullEvent;
    largest=std::max(largest,ratio);
  };
  const long double u=before.spectrum.alfvenSpeedMPerS;
  const auto& l0=before.ledger;
  const auto& l1=after.ledger;
  const auto receipt=[&](long double old,long double now,long double measured,long double bound) {
    const auto accumulation=8*std::numeric_limits<long double>::epsilon()*
        (std::fabs(old)+std::fabs(now)+std::fabs(measured));
    score((now-old)-measured,bound+accumulation);
  };
  receipt(l0.particleEnergyChangeJ,l1.particleEnergyChangeJ,change.energy,0);
  receipt(l0.particleParallelMomentumChangeKgMPerS,l1.particleParallelMomentumChangeKgMPerS,
          change.momentum,0);
  receipt(l0.backgroundParallelReceiptKgMPerS,l1.backgroundParallelReceiptKgMPerS,-change.momentum,0);
  for (const auto* waves:{&change.budget,&change.projected}) {
    score(change.energy+2*((*waves)[0]+(*waves)[1]),tolerance.energy);
    score(change.momentum+2*((*waves)[0]-(*waves)[1])/u,tolerance.momentum);
    for (std::size_t j=0;j<2;++j)
      score((*waves)[j]+(change.energy+(j==0?u:-u)*change.momentum)/4,
            (tolerance.energy+u*tolerance.momentum)/4);
  }
  for (std::size_t j=0;j<2;++j) {
    receipt(l0.magneticChangeJ[j],l1.magneticChangeJ[j],change.budget[j],0);
    receipt(l0.projectedMagneticChangeJ[j],l1.projectedMagneticChangeJ[j],change.projected[j],0);
  }
  return largest;
}

struct ControlLedger {
  std::size_t events = 0;
  long double largest = 0;

  void Observe(const A4::Cell& before,const A4::Cell& after,const A4::Outcome& event) {
    ++events;
    if (before.particles.size()!=after.particles.size()) {
      largest=FullEvent;
      return;
    }
    // Select the firing particle by the reported key. Only its plasma phase
    // can change. Waiting readers may update orbit views, rates and clocks.
    const A4::ParticleState* firingBefore=nullptr;
    const A4::ParticleState* firingAfter=nullptr;
    for (std::size_t i=0;i<before.particles.size();++i) {
      const auto& old=before.particles[i];
      const auto& current=after.particles[i];
      if (old.input.key!=current.input.key || old.input.weight!=current.input.weight) {
        largest=FullEvent;
        return;
      }
      if (old.input.key==event.particleKey) {
        firingBefore=&old;
        firingAfter=&current;
      } else if (old.particle.massKg!=current.particle.massKg
                 || old.particle.chargeC!=current.particle.chargeC
                 || old.particle.parallelMomentumKgMPerS!=current.particle.parallelMomentumKgMPerS
                 || old.particle.perpendicularMomentumKgMPerS!=current.particle.perpendicularMomentumKgMPerS) {
        largest=FullEvent;
        return;
      }
    }
    if (!firingBefore) {
      largest=FullEvent;
      return;
    }
    // Measure Delta E and Delta p in the plasma frame and Delta W in both
    // stored wave representations. Eqs. (2.5)-(2.6) require Delta E + 2
    // sum(Delta W) = 0 and Delta W_sigma = -(Delta E + u_sigma Delta p)/4.
    largest=std::max(largest,AuditLedger(before,after,
        MeasureTransfer(before,after,*firingBefore,*firingAfter),
        EventTolerance(before,after,event,*firingBefore,*firingAfter)));
  }
};

long double OrbitError(const RC::Orbit& observed, const RC::Orbit& expected) {
  return std::max({RelativeError(observed.invariantJ,expected.invariantJ),
      RelativeError(observed.waveGamma,expected.waveGamma),
      RelativeError(observed.energyInWaveFrameJ,expected.energyInWaveFrameJ),
      RelativeError(observed.momentumInWaveFrameKgMPerS,expected.momentumInWaveFrameKgMPerS),
      std::fabs(static_cast<long double>(observed.initialWavePitch)-expected.initialWavePitch)});
}

long double FrozenFixtureError(const A4::ParticleState& observed,const Ref::FixtureReferenceRow& expected) {
  // Compare pitches in absolute cosine units because the F-gap exit/return
  // crosses zero. Rates are compared relatively except that an inactive or
  // stopped branch must have exactly zero rates and no sampled outcome.
  long double largest=std::max({
      std::fabs(static_cast<long double>(observed.branches[0].wavePitch)-expected.pitchPlus),
      std::fabs(static_cast<long double>(observed.branches[1].wavePitch)-expected.pitchMinus),
      RelativeError(observed.totalRatePerS,expected.totalRate)});
  for (std::size_t i=0;i<expected.marks.size();++i)
    largest=std::max(largest,RelativeError(observed.ratesPerS[i],expected.marks[i]));
  return largest;
}

Result OrbitAndLedger() {
  auto result = StartResult("both wave branches share the stored plasma phase point",17);
  auto table = Evidence();
  table << "case,samples,max_orbit_error,max_rate_error,max_moment_error,max_ledger_fraction\n";
  long double orbitError=0,rateError=0,momentError=0,ledgerError=0,identityError=0;
  bool rebased=true;
  const auto audit = [&](const A4::Cell& cell,const A4::Outcome& event,const A4::Cell& before) {
    const auto& old=before.particles.front().particle;
    const auto& p = cell.particles.front();
    const auto other = 1-BranchIndex(event.branch);
    const auto oracle = IndependentOrbit(cell.spectrum,Branch(other),p.particle);
    const auto rebuilt = AuditRates(cell,p,other,oracle);
    orbitError = std::max(orbitError,OrbitError(p.branches[other].orbit,oracle));
    rateError = std::max(rateError,rebuilt.relative);
    momentError = std::max(momentError,rebuilt.moment);
    const auto& prior=before.particles.front();
    ledgerError = std::max(ledgerError,AuditLedger(before,cell,MeasureTransfer(before,cell,prior,p),
                                                  EventTolerance(before,cell,event,prior,p)));
    const auto& view=p.branches[other];
    if (view.activity==A4::BranchActivity::Active) {
      const auto& shared=cell.budgets[Offset(Branch(other),view.helicity)];
      rebased=rebased && view.state.bins.size()==shared.size();
      for (std::size_t i=0;i<view.state.bins.size() && i<shared.size();++i) {
        const auto& bin=view.state.bins[i];
        const auto& exact=shared[i];
        rebased=rebased && bin.anchorWavePitch==view.wavePitch
            && bin.sharedBudget.hiJ==exact.hiJ && bin.sharedBudget.loJ==exact.loJ
            && bin.sharedBudget.errorJ==exact.errorJ;
      }
    }

    // Delta C_other = (u_firing-u_other) Delta p_parallel along the old
    // firing orbit. Compare increments rather than rest-energy-sized
    // invariants; the subtraction error scales with the represented operands.
    const auto u = p.branches[BranchIndex(event.branch)].orbit.waveSpeedMPerS;
    const auto pDifference = static_cast<long double>(p.particle.parallelMomentumKgMPerS)
        -old.parallelMomentumKgMPerS;
    const auto actual = static_cast<long double>(p.branches[other].orbit.invariantJ)
        -IndependentOrbit(cell.spectrum,Branch(other),old).invariantJ;
    const auto scale = std::fabs(Energy(old))+std::fabs(Energy(p.particle));
    identityError = std::max(identityError,std::fabs(actual-2*u*pDifference)/scale);
  };

  auto study = TreeStudy(result.seed,1,64,true,16);
  for (unsigned i=0; i<Paths; ++i) {
    const auto branchIndex = i%2;
    const double sign = (i/2)%2 ? -1 : 1;
    const double pitch = sign*(.3125+(i%29)/128.0);
    study.input[0].weight=(i/8)%2 ? 2*Weight : Weight;
    Pin(study.input[0],Branch(branchIndex),pitch);
    study.config.seed = ReplicaSeed(result.seed,i);
    A4::Cell cell;
    if (!Initialize(result,study,cell)) break;
    const auto before = cell;
    const auto mark = static_cast<Mark>(2*branchIndex+(i/4)%2);
    const auto event = A4::Force(&cell,1,mark);
    if (!Accepted(result,event,"FWE17 forced event")) break;
    if (!event.jumped) {
      Fail(result,"FWE17 force produced no committed event");
      break;
    }
    audit(cell,event,before);
  }
  table << "orbit," << Paths << ',' << orbitError << ',' << rateError << ','
        << momentError << ',' << ledgerError << '\n';

  // F-gap follows two minus events along a single pinned orbit. The plus
  // branch changes Right -> Inactive -> Left while the minus branch lands
  // on its own canonical reflecting edge, rather than taking a full h.
  auto gap = TreeStudy(result.seed,1,64,true);
  const auto atZero = OnOrbit(gap.plus,0);
  const auto minusAtZero = FixtureOrbit(gap.config.spectrum,RC::Branch::AgainstB,atZero);
  gap.input[0].particle = atZero;
  Pin(gap.input[0],RC::Branch::AgainstB,minusAtZero.initialWavePitch+PitchStep);
  A4::Cell gapCell;
  if (Initialize(result,gap,gapCell)) {
    const auto& p = gapCell.particles[0];
    long double frozenGapError=FrozenFixtureError(p,Ref::FGapTrajectory[0]);
    bool crossed = p.branches[0].activity == A4::BranchActivity::Active
        && p.branches[0].helicity == RC::Helicity::Right;
    for (unsigned i=0; i<2; ++i) {
      const auto before = gapCell;
      const auto event = A4::Force(&gapCell,1,Mark::MinusMinus);
      if (!Accepted(result,event,"F-gap crossing")) { crossed=false; break; }
      audit(gapCell,event,before);
      frozenGapError=std::max(frozenGapError,
          FrozenFixtureError(gapCell.particles[0],Ref::FGapTrajectory[i+1]));
      const auto& rebuilt = gapCell.particles[0].branches[0];
      if (i==0) crossed = crossed && rebuilt.activity == A4::BranchActivity::Inactive;
      else crossed = crossed && rebuilt.activity == A4::BranchActivity::Active
          && rebuilt.helicity == RC::Helicity::Left
          && gapCell.particles[0].branches[1].prepared.atEdge
          && gapCell.particles[0].ratesPerS[2] == 0;
    }
    Check(result,"gap_trajectory_right_inactive_left",crossed);
    Bound(result,"independent_gap_trajectory_rates_and_pitch_error",frozenGapError,RateTolerance,"1");
  }

  // Only a populated sharp interface uses a distinct D,b for each side.
  // Independent geometry identifies opposite bin numbers at positive pitch.
  A4::Cell edge;
  if (Initialize(result,EdgeStudy(result.seed),edge)) {
    const auto& b = edge.particles[1];
    const auto& side = b.branches[0];
    const auto rates = AuditRates(edge,b,0,gap.plus);
    Check(result,"transmission_edge_partition",side.prepared.atEdge
        && side.prepared.minusReadBin == 1 && side.prepared.plusReadBin == 0);
    Bound(result,"independent_transmission_edge_rates_error",
          FrozenFixtureError(b,Ref::FEdgeBeforeE1B),RateTolerance,"1");
    // Compare actual represented marks and target spacings to the
    // independent F-edge deck (eq. 3.2). The signed momentum moment
    // uses the actual transfer proposal in kg m/s per second.
    const auto& step=side.prepared;
    const long double dm=static_cast<long double>(step.minus.state.wavePitch)-side.wavePitch;
    const long double dp=static_cast<long double>(step.plus.state.wavePitch)-side.wavePitch;
    const std::array<long double,3> observed{{
        b.ratesPerS[0]*dm+b.ratesPerS[1]*dp,
        b.ratesPerS[0]*dm*dm+b.ratesPerS[1]*dp*dp,
        (b.ratesPerS[0]*step.minus.canonicalParallelMomentumChangeKgMPerS+
         b.ratesPerS[1]*step.plus.canonicalParallelMomentumChangeKgMPerS)/b.input.weight}};
    for (std::size_t i=0;i<observed.size();++i)
      Bound(result,"independent_transmission_moment_"+std::to_string(i),
            RelativeError(observed[i],Ref::FEdgeTransmissionMoments[i]),32*Eps,"1");
    rateError = std::max(rateError,rates.relative);
    momentError = std::max(momentError,rates.moment);
  }
  // Independently audit eq. (2.6) on the actual 64-event phase-space
  // endpoints. Both branch stores, not just their sum, must be compatible
  // with the observed weighted particle energy and momentum changes.
  auto chain=TreeStudy(result.seed,1,64,true,128);
  chain.input[0].maximumPitchStep=1.0/256;
  chain.input[0].weight=2*Weight;
  A4::Cell evolving;
  if (Initialize(result,chain,evolving)) {
    const auto initial=evolving;
    unsigned count=0;
    TransferTolerance sequenceTolerance{0,0};
    for (;count<64;++count) {
      const auto earlier=evolving;
      const auto e=A4::Advance(&evolving,FullEvent);
      if (!Accepted(result,e,"FWE17 branch-total event sequence") || !e.jumped) break;
      audit(evolving,e,earlier);
      const auto tolerance=EventTolerance(earlier,evolving,e,earlier.particles.front(),
                                          evolving.particles.front());
      sequenceTolerance.energy+=tolerance.energy;
      sequenceTolerance.momentum+=tolerance.momentum;
    }
    Check(result,"branch_totals_sampled_for_64_events",count==64);
    const auto total=MeasureTransfer(initial,evolving,initial.particles.front(),evolving.particles.front());
    const long double speed=initial.spectrum.alfvenSpeedMPerS;
    const long double limit=(sequenceTolerance.energy+speed*sequenceTolerance.momentum)/4;
    for (unsigned j=0;j<2;++j) {
      const long double expected=-(total.energy+(j==0?speed:-speed)*total.momentum)/4;
      const auto residual=std::max(std::fabs(total.budget[j]-expected),
                                   std::fabs(total.projected[j]-expected));
      Bound(result,"independent_branch_total_"+std::to_string(j),residual,limit,"J");
      table << "branch_total," << count << ',' << j << ',' << total.budget[j] << ','
            << residual << ',' << limit << '\n';
    }
  }
  Bound(result,"other_orbit_lorentz_relative_error",orbitError,RateTolerance,"1");
  Bound(result,"other_orbit_rate_relative_error",rateError,RateTolerance,"1");
  Bound(result,"plasma_chart_jump_moment_error",momentError,32*Eps,"1");
  Bound(result,"other_orbit_signed_invariant_error",identityError,64*Eps,"1");
  Bound(result,"cell_ledger_fraction_of_bound",ledgerError,1,"1");
  Check(result,"rebuilt_other_orbit_keeps_the_exact_shared_anchor",rebased);
  Publish(result,"FWE17.csv",table);
  return result;
}

void Encode(std::ostream& out, const RC::Particle& p) {
  out << p.massKg << ',' << p.chargeC << ',' << p.parallelMomentumKgMPerS
      << ',' << p.perpendicularMomentumKgMPerS << ';';
}

void Encode(std::ostream& out, const RC::Orbit& o) {
  out << static_cast<unsigned>(o.branch) << ',' << o.massKg << ',' << o.chargeC
      << ',' << o.waveSpeedMPerS << ',' << o.waveGamma << ',' << o.energyInWaveFrameJ
      << ',' << o.momentumInWaveFrameKgMPerS << ',' << o.invariantJ
      << ',' << o.initialWavePitch << ',' << o.stationaryInWaveFrame << ';';
}

void Encode(std::ostream& out, const A4::Budget& b) {
  out << b.hiJ << ',' << b.loJ << ',' << b.errorJ << ';';
}

void Encode(std::ostream& out, const FWE::BinAnchorState& b) {
  out << b.magneticEnergyJ << ',' << b.anchorWavePitch << ',' << b.anchorMagneticJ << ';';
  Encode(out,b.sharedBudget);
}

void Encode(std::ostream& out, const A4::Clock& c) {
  out << c.anchorTimeS << ',' << c.anchorOpticalDepth << ',' << c.ratePerS
      << ',' << c.deadlineS << ',' << c.armed << ',' << c.paused << ',' << c.due << ';';
}

void Encode(std::ostream& out, const FWE::OneBinTarget& t) {
  Encode(out,t.before);
  Encode(out,t.after);
  Encode(out,t.sharedBudget);
  const auto& x=t.exchange;
  out << t.state.wavePitch << ',' << t.state.magneticEnergyJ << ',' << t.state.anchorWavePitch
      << ',' << t.state.anchorMagneticJ << ',' << t.depletion
      << ',' << static_cast<unsigned>(x.branch) << ',' << static_cast<unsigned>(x.helicity)
      << ',' << x.bin << ',' << x.particleEnergyChangeJ << ',' << x.magneticEnergyChangeJ
      << ',' << t.canonicalEnergyChangeJ << ',' << t.canonicalParallelMomentumChangeKgMPerS
      << ',' << t.encodedEnergyChangeJ << ',' << t.encodedParallelMomentumChangeKgMPerS
      << ',' << t.actualMagneticChangeJ << ',' << t.particleEnergyRoundoffJ
      << ',' << t.particleMomentumRoundoffKgMPerS << ',' << t.magneticRoundoffJ
      << ',' << t.totalEnergyResidualJ << ',' << t.canonicalPseudomomentumResidualKgMPerS
      << ',' << t.particleEnergyRoundoffBoundJ << ',' << t.parallelMomentumRoundoffBoundKgMPerS
      << ',' << t.magneticRoundoffBoundJ << ',' << t.depletionRoundoffBoundJ
      << ',' << t.totalEnergyRoundoffBoundJ << ',' << t.canonicalPseudomomentumRoundoffBoundKgMPerS << ';';
}

bool SameStream(const Transport::KeyedRandomStreamState& a,
                const Transport::KeyedRandomStreamState& b) {
  return a.schema==b.schema && a.keyIdentity==b.keyIdentity && a.integerState==b.integerState
      && a.hasSpareNormal==b.hasSpareNormal && a.spareNormal==b.spareNormal
      && std::signbit(a.spareNormal)==std::signbit(b.spareNormal);
}

bool SameClock(const A4::Clock& a, const A4::Clock& b) {
  auto lhs=Evidence(), rhs=Evidence();
  lhs << std::hexfloat;
  rhs << std::hexfloat;
  Encode(lhs,a);
  Encode(rhs,b);
  return lhs.str()==rhs.str();
}

void Encode(std::ostream& out,const FWE::MultiBinOptions& options) {
  out << static_cast<unsigned>(options.helicity) << ',' << options.lowerWavePitch << ','
      << options.upperWavePitch << ',' << options.maximumPitchStep << ',' << options.particleWeight
      << ',' << options.maximumHalvings << ',' << options.lowerStops << ',' << options.upperStops
      << ',' << static_cast<unsigned>(options.control) << ',' << options.sharedBudget << ';';
}

std::string StateRecord(const A4::Cell& cell) {
  // Representation-preserving checkpoint witness. Hex floating output
  // includes the sign of zero and avoids reading indeterminate long-double
  // padding. Every potentially changed row of plan 4.6 appears here.
  auto record=Evidence();
  record << std::hexfloat << cell.nowS << ',' << cell.seed << ',' << cell.initialized
         << ',' << static_cast<unsigned>(cell.control) << ';';
  const auto& spectrum=cell.spectrum;
  record << spectrum.identity << ',' << spectrum.generation << ',' << spectrum.epochS
         << ',' << spectrum.polarizationResolved << ',' << spectrum.volumeM3
         << ',' << spectrum.meanMagneticFieldT << ',' << spectrum.alfvenSpeedMPerS
         << ',' << spectrum.vacuumPermeabilityHPerM << ';';
  for (const auto edge:spectrum.kEdgesPerM) record << edge << ',';
  record << ';';
  for (const auto& a:cell.spectrum.magneticEnergyJ) {
    for (double w:a) record << w << ',';
    record << ';';
  }
  for (const auto& a:cell.budgets) {
    for (const auto& b:a) Encode(record,b);
    record << ';';
  }
  for (const auto& a:cell.readers) {
    for (const auto& b:a) {
      for (auto key:b) record << key << ',';
      record << ';';
    }
    record << ';';
  }
  for (const auto& p:cell.particles) {
    record << p.input.key << ',' << p.eventIndex << ',' << p.streamKey
           << ',' << p.lastBranch
           << ',' << static_cast<unsigned>(p.prematureMark)
           << ',' << p.random.schema << ',' << p.random.keyIdentity
           << ',' << p.random.integerState << ',' << p.random.hasSpareNormal
           << ',' << p.random.spareNormal << ',' << p.totalRatePerS << ';';
    Encode(record,p.particle);
    Encode(record,p.input.particle);
    record << p.input.weight << ',' << p.input.maximumPitchStep << ',' << p.input.maximumHalvings
           << ',' << p.input.enabled[0] << ',' << p.input.enabled[1] << ',' << p.input.usePinnedStart
           << ',' << static_cast<unsigned>(p.input.pinnedBranch) << ',' << p.input.pinnedWavePitch << ';';
    Encode(record,p.clock);
    for (unsigned b=0;b<2;++b) {
      Encode(record,p.input.stops[b]);
      Encode(record,p.staleRateOrbits[b]);
      record << p.staleRatePitches[b] << ';';
    }
    for (auto n:p.branchPreparations) record << n << ',';
    for (auto q:p.ratesPerS) record << q << ',';
    for (const auto& b:p.branches) {
      record << static_cast<unsigned>(b.activity) << ',' << static_cast<unsigned>(b.helicity)
             << ',' << b.wavePitch << ',' << b.state.wavePitch << ','
             << b.context.constraintJ << ',' << b.context.lowerWavePitch << ','
             << b.context.upperWavePitch << ',' << b.context.ready << ';';
      Encode(record,b.orbit);
      Encode(record,b.context.orbit);
      Encode(record,b.context.settings);
      for (auto bin:b.readBins) record << bin << ',';
      record << ';';
      for (const auto& bin:b.state.bins) Encode(record,bin);
      for (const auto& bin:b.context.initialBins) Encode(record,bin);
      for (const auto& g:b.context.bins) {
        record << g.lowerWavePitch << ',' << g.upperWavePitch << ',' << g.normalization
               << ',' << g.supported << ',' << g.component << ';';
      }
      const auto& step = b.prepared;
      record << static_cast<unsigned>(step.status.code) << ',' << step.status.message
             << ',' << step.rates.minusPerS << ',' << step.rates.plusPerS
             << ',' << step.atEdge << ',' << step.minusReadBin << ',' << step.plusReadBin << ';';
      for (const auto& c:{step.minusCoefficients,step.plusCoefficients})
        record << c.d << ',' << c.dPrime << ',' << c.jacobian << ',' << c.jacobianPrime
               << ',' << c.diffusion << ',' << c.drift << ';';
      Encode(record,step.minus);
      Encode(record,step.plus);
    }
  }
  const auto& l = cell.ledger;
  record << l.particleEnergyChangeJ << ',' << l.particleParallelMomentumChangeKgMPerS
         << ',' << l.totalEnergyResidualJ << ',' << l.canonicalPseudomomentumResidualKgMPerS
         << ',' << l.energyBoundJ << ',' << l.pseudomomentumBoundKgMPerS
         << ',' << l.backgroundParallelReceiptKgMPerS << ';';
  for (unsigned i=0;i<2;++i)
    record << l.magneticChangeJ[i] << ',' << l.projectedMagneticChangeJ[i]
           << ',' << l.branchResidualJ[i] << ',' << l.branchBoundJ[i] << ';';
  return record.str();
}

bool SharedHalvingRegression(std::ostream& evidence) {
  auto fixture=Background(0);
  const auto branch=RC::Branch::AlongB;
  const auto helicity=RC::Helicity::Left;
  const auto k=ResonanceScale(fixture.config.spectrum,fixture.plus);
  SetEdges(fixture,{k/.999,k/.5});
  constexpr double start=Ref::Halving_start;
  constexpr double rootDistance=Ref::Halving_root_distance;
  const auto a=Constraint(fixture.plus,Weight);
  const long double initial=a*rootDistance;
  SetBudget(fixture,branch,helicity,0,initial);
  const auto array=Offset(branch,helicity);
  const auto& spectrum=fixture.config.spectrum;
  auto state=FWE::MakeMultiBinState(start,spectrum.magneticEnergyJ[array]);
  state.bins[0].sharedBudget=fixture.config.budgets[array][0];
  state.bins[0].anchorMagneticJ=initial;
  FWE::MultiBinOptions options;
  options.maximumPitchStep=Ref::Halving_step;
  options.particleWeight=Weight;
  options.helicity=helicity;
  options.sharedBudget=true;
  // A stop beyond the connected component remains declared on the
  // particle but cannot cut this local stencil. A reachable stop must
  // still cut, and a start beyond a stop remains InvalidInput.
  options.upperStops=true;
  options.upperWavePitch=-.25;
  const auto outside=FWE::PrepareSupportOnOrbit(spectrum,fixture.plus,options,state);
  options.upperWavePitch=-.75;
  const auto inside=FWE::PrepareSupportOnOrbit(spectrum,fixture.plus,options,state);
  options.upperWavePitch=-.995;
  const auto crossed=FWE::PrepareSupportOnOrbit(spectrum,fixture.plus,options,state);
  options.upperStops=false;
  const auto prepared=FWE::PrepareSupportOnOrbit(spectrum,fixture.plus,options,state);
  if (!prepared.status.ok()) {
    evidence << prepared.status.message << '\n';
    return false;
  }
  const auto full=FWE::PrepareMultiBinStep(prepared.context,state);
  auto context=prepared.context;
  context.settings.maximumHalvings=Ref::HalvingLimit;
  const auto half=FWE::PrepareMultiBinStep(context,state);

  // The full trial reaches the root and fails stencil positivity. The
  // accepted half-step travels h/2, so B_after = a(d_root-h/2) > 0 [J].
  const long double remaining=std::fma(-a,Ref::Halving_step/2,initial);
  const auto& target=half.plus;
  long double change=0;
  const auto forged=FWE::AuditSharedBudgetTransfer(state.bins[0].sharedBudget,{},
      start,Ref::Halving_target,a,true,remaining,&change);
  evidence << "full=" << full.status.message << ", half=" << half.status.message
           << ", expected residual J=" << remaining
           << ", stored residual J=" << target.state.magneticEnergyJ
           << ", forged depletion=" << forged.message << '\n'
           << "stop outside component=" << outside.status.message
           << ", reachable stop=" << inside.status.message
           << ", crossed stop=" << crossed.status.message << '\n';
  return full.status.code==Ref::Halving_full &&
      full.status.message.find("positivity")!=std::string::npos &&
      half.status.code==Ref::Halving_half && half.rates.plusPerS>0 &&
      target.state.wavePitch==Ref::Halving_target &&
      !target.depletion && target.depletionRoundoffBoundJ==0 &&
      RelativeError(remaining,a*Ref::Halving_remaining_per_slope)<=32*Eps &&
      target.state.magneticEnergyJ==static_cast<double>(remaining) &&
      forged.code==Ref::Halving_forged &&
      outside.status.ok() && !outside.context.settings.upperStops &&
      outside.context.upperWavePitch==prepared.context.upperWavePitch &&
      inside.status.ok() && inside.context.settings.upperStops &&
      inside.context.upperWavePitch==-.75 && crossed.status.code==JumpCode::InvalidInput;
}

void RootCases(Result& result, std::ostringstream& table) {
  std::ostringstream halving;
  Check(result,"rejected_depletion_does_not_survive_halving",SharedHalvingRegression(halving));
  result.configuration.push_back("shared_halving="+halving.str());
  // A binary64 midpoint with an exactly declared low term. The same scalar
  // midpoint rounds down under ties-to-even, but the full sum with +lo lies
  // above 1/2 ULP. This isolates double rounding in the shared projection.
  const double lower=std::ldexp(1.0,-33);
  const double upper=std::nextafter(lower,1.0);
  const auto midpoint=static_cast<long double>(lower)+std::ldexp(1.0L,-86);
  const auto low=std::ldexp(1.0L,-110);
  bool projected=true;
  for (const int s:{-1,0,1}) {
    double value=0;
    const auto status=FWE::ProjectSharedBudget({midpoint,s*low,0},&value);
    projected=projected && status.ok() && value==(s>0?upper:lower);
  }
  Check(result,"two_term_midpoint_rounds_without_double_rounding",projected);

  auto study=G1(result.seed,2);
  const auto a=Constraint(study.plus,Weight), h=a*PitchStep;
  A4::Cell untouched;
  if (!Initialize(result,study,untouched)) return;
  const auto original = StateRecord(untouched);
  const auto plus=RC::Branch::AlongB;
  const auto right=RC::Helicity::Right;
  const auto array=Offset(plus,right);
  for (const auto& row:Ref::RootReferences) {
    const std::string label=row.name;
    const long double low=row.lowPitch ? a*row.lowPitch : row.residualJ;
    const long double uncertainty=a*row.uncertaintyPitch;
    SetBudget(study,plus,right,0,h*row.budgetQuanta,low,uncertainty);
    auto candidate=untouched;
    const auto pre=A4::Initialize(study.config,study.input,&candidate);
    table << "root," << label << ',' << static_cast<int>(pre.status.code) << ",0,0,0\n";
    Check(result,label+"_frozen_preparation",pre.status.code==row.preparation);
    if (row.preparation==JumpCode::Unresolved) {
      Check(result,label+"_unresolved_without_publish",StateRecord(candidate)==original);
      continue;
    }
    if (!Accepted(result,pre,"FWE18 feasible depletion setup")) continue;
    const auto& next=candidate.particles.front().branches[0].prepared.plus;
    Check(result,label+"_frozen_target",next.depletion==row.depletes && next.state.wavePitch==row.target
        && (row.depletes ? next.state.magneticEnergyJ==0
                         : next.state.magneticEnergyJ==static_cast<double>(low)));
    const auto previous=StateRecord(candidate);
    const auto event=A4::Force(&candidate,1,Mark::PlusPlus);
    if (!row.commits) {
      // R remains positive at the first target. At the next preparation,
      // R/a is smaller than the first binary64 spacing. The transaction
      // must therefore reject, keeping the pre-event cell and its clocks.
      Check(result,label+"_next_preparation_rolls_back",
            event.status.code==JumpCode::Unresolved && event.stage==A4::Stage::FiringBranch
            && !event.jumped && StateRecord(candidate)==previous);
      continue;
    }
    if (!Accepted(result,event,"FWE18 depletion interval commit")) continue;
    Check(result,label+"_published_the_common_root",event.jumped && event.transfer.depletion
         && candidate.particles.front().branches[0].wavePitch==row.target
         && candidate.spectrum.magneticEnergyJ[array][0]==0);
    // The independent endpoints give max |a delta_z - B_true| =
    // |a delta_z - B| + e_B, represented here by |low| + uncertainty.
    Bound(result,label+"_interval_depletion_bound",
          RelativeError(event.transfer.depletionRoundoffBoundJ,std::fabs(low)+uncertainty),
          RateTolerance,"1");
  }

  // Replay the integer depletion witness without rebuilding anchors from
  // rounded W. Nine A events and one B event leave m=0 exactly.
  const auto starting=G1(result.seed,2);
  if (!Initialize(result,starting,untouched)) return;
  bool exact=true;
  for (const auto& entry:Ref::G1ExhaustionSequence) {
    const auto event=A4::Force(&untouched,entry[0],static_cast<Mark>(entry[1]));
    if (!Accepted(result,event,"FWE18 exact depletion witness")) { exact=false; break; }
    exact=exact && event.jumped && untouched.budgets[array][0].errorJ==0;
  }
  Check(result,"g1_exact_zero_after_rebase_witness",exact
      && untouched.budgets[array][0].hiJ==0 && untouched.budgets[array][0].loJ==0);
}

bool FinishPath(Result& result,A4::Cell& cell,long double time,std::vector<A4::Outcome>* events=nullptr) {
  for (unsigned e=0;e<EventLimit;++e) {
    auto event=A4::Advance(&cell,time);
    if (!Accepted(result,event,"A4 path advance")) return false;
    if (!event.jumped) return true;
    if (events) events->push_back(std::move(event));
  }
  Fail(result,"A4 path exceeded the event bound before reaching the declared cutoff");
  return false;
}

long double ZError(long double observed,long double expected,long double se) {
  return se>0 ? std::fabs(observed-expected)/se : RelativeError(observed,expected);
}

struct ObservedG1 {
  std::array<std::map<std::array<unsigned,3>,std::size_t>,2> classes;
  std::array<std::array<unsigned,3>,2> indicators{};
  std::array<unsigned,2> quanta{};
  long double ratesError=0;
  bool integerBudget=true;
  bool completed=false;
};

std::array<unsigned,3> Nodes(const A4::Cell& cell) {
  std::array<unsigned,3> result{};
  for (std::size_t i=0;i<cell.particles.size();++i) {
    const auto node=32*(cell.particles[i].branches[0].wavePitch-.25);
    if (!std::isfinite(node) || node<0 || node>16 || node!=std::floor(node))
      return {{17,17,17}};
    result[i]=static_cast<unsigned>(node);
  }
  return result;
}

unsigned Quanta(const A4::Cell& cell,const std::array<unsigned,3>& node) {
  unsigned sum=0;
  for (std::size_t i=0;i<cell.particles.size();++i) sum+=node[i];
  const auto total=12*cell.particles.size();
  if (sum>total || node[0]>16) return std::numeric_limits<unsigned>::max();
  return static_cast<unsigned>(total-sum);
}

ObservedG1 SampleG1(Result& result,unsigned n,const double* times,A4::Control control,
                    ControlLedger* ledger=nullptr) {
  auto study=G1(result.seed,n);
  study.config.control=control;
  const auto quantum=Constraint(study.plus,Weight)*PitchStep;
  ObservedG1 observed;
  for (unsigned r=0;r<Paths;++r) {
    study.config.seed=ReplicaSeed(result.seed,r);
    A4::Cell cell;
    if (!Initialize(result,study,cell)) return observed;
    unsigned steps=0;
    for (unsigned t=0;t<2;++t) {
      while (steps++<EventLimit) {
        const auto node=Nodes(cell);
        const unsigned m=Quanta(cell,node);
        if (m==std::numeric_limits<unsigned>::max()) {
          Fail(result,"G1 departed its exact dyadic lattice or crossed physical depletion");
          return observed;
        }
        if (control==A4::Control::None) {
          // W = (12N-sum j_i) a h is an exact finite-state invariant,
          // independent of the anchor machinery. An FMA retains the low
          // term of the represented multiplication in this test oracle.
          const auto& b=cell.budgets[1][0];
          const auto hi=quantum*m;
          const auto lo=std::fma(quantum,m,-hi);
          observed.integerBudget=observed.integerBudget && b.errorJ==0
              && (b.hiJ-hi)+(b.loJ-lo)==0;
          for (std::size_t i=0;i<n;++i) {
            const auto& p=cell.particles[i];
            const double z=.25+PitchStep*node[i];
            const auto coeff=DiffusionDrift(study.config.spectrum,study.plus,z,
                                             static_cast<double>(hi+lo),0);
            const auto expected=m>0 && node[i]>0 && node[i]<16
                ? StencilRates(coeff,coeff,PitchStep,PitchStep)
                : std::array<long double,2>{{0,0}};
            observed.ratesError=std::max({observed.ratesError,
                RelativeError(p.ratesPerS[0],expected[0]),RelativeError(p.ratesPerS[1],expected[1])});
          }
        }
        A4::Cell before;
        if (ledger) before=cell;
        const auto advance=A4::Advance(&cell,times[t]);
        if (!Accepted(result,advance,"FWE18 lattice path")) return observed;
        if (!advance.jumped) break;
        if (ledger) ledger->Observe(before,cell,advance);
      }
      if (steps>=EventLimit) {
        Fail(result,"FWE18 lattice path exceeded frozen event bound");
        return observed;
      }
      const auto nodes=Nodes(cell);
      const auto m=Quanta(cell,nodes);
      if (m==std::numeric_limits<unsigned>::max()) {
        Fail(result,"G1 cutoff state departed the declared lattice or depletion boundary");
        return observed;
      }
      ++observed.classes[t][nodes];
      observed.indicators[t][0]+=m==0;
      observed.indicators[t][1]+=nodes[0]==16;
      observed.indicators[t][2]+=nodes[0]==0;
      observed.quanta[t]+=m;
    }
  }
  observed.completed=true;
  return observed;
}

long double ScoreG1(const ObservedG1& observed,const Ref::G1ReferenceRow* begin,
                    const Ref::G1ReferenceRow* end,std::ostringstream* table,unsigned n) {
  long double largest=0;
  for (unsigned t=0;t<2;++t) {
    std::array<long double,3> p{};
    long double e=0,e2=0,pooledP=0;
    std::size_t pooledCount=0,seen=0;
    const auto count=[&](const std::array<unsigned,3>& key) {
      const auto found=observed.classes[t].find(key);
      return found==observed.classes[t].end() ? std::size_t(0) : found->second;
    };
    const auto z=[&](std::size_t actual,long double probability) {
      const auto p=std::max(0.0L,std::min(1.0L,probability));
      return ZError(static_cast<long double>(actual)/Paths,p,std::sqrt(p*(1-p)/Paths));
    };
    long double classZ=0;
    for (auto row=begin;row!=end;++row) {
      const auto probability=row->probability[t];
      const auto got=count(row->node);
      seen+=got;
      if (probability*Paths<25) {
        pooledCount+=got;
        pooledP+=probability;
      } else classZ=std::max(classZ,z(got,probability));
      if (row->quanta==0) p[0]+=probability;
      if (row->node[0]==16) p[1]+=probability;
      if (row->node[0]==0) p[2]+=probability;
      e+=row->quanta*probability;
      e2+=row->quanta*row->quanta*probability;
    }
    if (seen!=Paths) classZ=FullEvent;
    classZ=std::max(classZ,z(pooledCount,pooledP));
    for (unsigned j=0;j<3;++j) classZ=std::max(classZ,z(observed.indicators[t][j],p[j]));
    classZ=std::max(classZ,ZError(static_cast<long double>(observed.quanta[t])/Paths,e,
                                 std::sqrt(std::max(0.0L,e2-e*e)/Paths)));
    if (table) *table << "g1," << n << ',' << t << ',' << classZ << ','
                       << observed.indicators[t][0] << ',' << observed.quanta[t] << '\n';
    largest=std::max(largest,classZ);
  }
  return largest;
}

Result SharedLattice() {
  auto result=StartResult("independent finite shared-bin master equation",18);
  auto table=Evidence();
  table << "case,fixture,checkpoint,max_z,depleted,quanta_sum\n";
  RootCases(result,table);
  for (unsigned n:{2,3}) {
    const auto* times=n==2?Ref::G1N2TimesS:Ref::G1N3TimesS;
    const auto* first=n==2?std::begin(Ref::G1N2):std::begin(Ref::G1N3);
    const auto* last=n==2?std::end(Ref::G1N2):std::end(Ref::G1N3);
    const auto observed=SampleG1(result,n,times,A4::Control::None);
    Bound(result,"g1_"+std::to_string(n)+"_joint_class_and_observable_z",
          ScoreG1(observed,first,last,&table,n),6,"SE");
    Bound(result,"g1_"+std::to_string(n)+"_every_visited_rate",
          observed.ratesError,RateTolerance,"1");
    Check(result,"g1_"+std::to_string(n)+"_every_integer_budget",observed.integerBudget);
  }
  Publish(result,"FWE18.csv",table);
  return result;
}

struct TreeSample {
  std::map<std::pair<unsigned,unsigned>,std::size_t> paths;
  std::array<unsigned,8> depth{};
  long double phaseError=0,rateError=0;
  bool completed=false;
};

TreeSample SampleTree(Result& r,unsigned particles,unsigned depth,double time,
                      const Ref::TreeReferenceRow* begin,const Ref::TreeReferenceRow* end,
                      A4::Control control,ControlLedger* ledger=nullptr) {
  auto fixture=TreeStudy(r.seed,particles);
  fixture.config.control=control;
  std::map<std::pair<unsigned,unsigned>,const Ref::TreeReferenceRow*> reference;
  for (auto row=begin;row!=end;++row) reference.emplace(std::make_pair(row->depth,row->path),row);
  TreeSample sample;
  for (unsigned i=0;i<Paths;++i) {
    A4::Cell cell;
    fixture.config.seed=ReplicaSeed(r.seed,i);
    if (!Initialize(r,fixture,cell)) return sample;
    unsigned events=0,path=0;
    while (events<=depth) {
      if (control==A4::Control::None) {
        // The exact tree is the sequence of orbit transfers; rebuild the
        // rates at each visited node from its actual common phase point,
        // with the frozen fixture's fixed mesh and W arrays.
        for (const auto& p:cell.particles) {
          for (unsigned b=0;b<2;++b) {
            const auto expected=IndependentOrbit(cell.spectrum,Branch(b),p.particle);
            const auto error=AuditRates(cell,p,b,expected);
            sample.rateError=std::max(sample.rateError,error.relative);
          }
        }
      }
      A4::Cell before;
      if (ledger) before=cell;
      const auto next=A4::Advance(&cell,time);
      if (!Accepted(r,next,"FWE19 tree path")) return sample;
      if (!next.jumped) break;
      // Audit even the last event that moves the path into the overflow class.
      if (ledger) ledger->Observe(before,cell,next);
      path=(path<<3) | (4*static_cast<unsigned>(next.particleKey-1)+static_cast<unsigned>(next.mark));
      ++events;
    }
    ++sample.depth[events];
    if (events>depth) continue;
    const auto label=std::make_pair(events,path);
    ++sample.paths[label];
    const auto row=reference.find(label);
    if (row==reference.end()) {
      Fail(r,"engine event sequence absent from the independently generated tree");
      return sample;
    }
    if (control==A4::Control::None) {
      for (unsigned p=0;p<particles;++p) {
        const auto& actual=cell.particles[p].particle;
        sample.phaseError=std::max(sample.phaseError,RelativeError(
            actual.parallelMomentumKgMPerS,row->second->parallelMomentum[p]));
      }
    }
  }
  sample.completed=true;
  return sample;
}

std::string PhysicalClass(const Ref::TreeReferenceRow& row,unsigned particles) {
  // The reference has roundoff-separated equivalence classes. Group its
  // own emitted p_parallel values to 12 significant digits, after matching
  // the candidate's actual coordinates to the unrounded row in SampleTree.
  auto key=Evidence();
  key << row.depth << std::scientific << std::setprecision(11);
  for (unsigned i=0;i<particles;++i) key << ':' << row.parallelMomentum[i];
  return key.str();
}

long double ScoreTree(const TreeSample& sample,const Ref::TreeReferenceRow* begin,
      const Ref::TreeReferenceRow* end,unsigned particles,unsigned depth,double overflow,
      std::ostringstream* table) {
  using Class=std::pair<long double,std::size_t>;
  std::map<std::string,Class> classes;
  std::array<long double,8> countProb{};
  countProb[depth+1]=overflow;
  for (auto row=begin;row!=end;++row) {
    const auto count=sample.paths.find(std::make_pair(row->depth,row->path));
    auto& group=classes[PhysicalClass(*row,particles)];
    group.first+=row->probability;
    group.second+=count==sample.paths.end()?0:count->second;
    countProb[row->depth]+=row->probability;
  }
  const auto z=[&](std::size_t n,long double p) {
    p=std::max(0.0L,std::min(1.0L,p));
    return ZError(static_cast<long double>(n)/Paths,p,std::sqrt(p*(1-p)/Paths));
  };
  long double largest=0;
  for (unsigned i=0;i<=depth+1;++i) {
    const auto residual=z(sample.depth[i],countProb[i]);
    largest=std::max(largest,residual);
    if (table) *table << particles << ",depth," << i << ',' << countProb[i]
                     << ',' << sample.depth[i] << ',' << residual << '\n';
  }
  Class pooled{0,0};
  for (const auto& group:classes) {
    const auto& pr=group.second;
    if (pr.first*Paths<25) {
      pooled.first+=pr.first;
      pooled.second+=pr.second;
    } else largest=std::max(largest,z(pr.second,pr.first));
  }
  return std::max(largest,z(pooled.second,pooled.first));
}

Result EventTrees() {
  auto result=StartResult("independent two-branch cell event trees",19);
  auto table=Evidence();
  table << "particles,kind,class,expected_probability,events,z\n";
  for (unsigned p:{1,2}) {
    const auto* begin=p==1?std::begin(Ref::G2):std::begin(Ref::G3);
    const auto* end=p==1?std::end(Ref::G2):std::end(Ref::G3);
    const unsigned depth=p==1?6:4;
    const auto time=p==1?Ref::G2TimeS:Ref::G3TimeS;
    const auto overflow=p==1?Ref::G2Overflow:Ref::G3Overflow;
    const auto sampled=SampleTree(result,p,depth,time,begin,end,A4::Control::None);
    const auto suffix="_"+std::to_string(p);
    Bound(result,"tree_joint_class_z"+suffix,ScoreTree(sampled,begin,end,p,depth,overflow,&table),6,"SE");
    Bound(result,"tree_stored_phase_relative_error"+suffix,sampled.phaseError,RateTolerance,"1");
    Bound(result,"tree_every_visited_rate"+suffix,sampled.rateError,RateTolerance,"1");
  }
  Publish(result,"FWE19.csv",table);
  return result;
}

bool InstallDeadline(A4::Cell& cell,std::uint64_t key,long double when) {
  const auto found=std::find_if(cell.particles.begin(),cell.particles.end(),
                                  [&](const A4::ParticleState& p){return p.input.key==key;});
  if (found==cell.particles.end() || found->totalRatePerS<=0 || when<cell.nowS) return false;
  auto clock=found->clock;
  // At the witness anchor time t_a, tau = Q (t_deadline-t_a).
  // Keeping t_a fixed exposes a re-rating that mistakenly integrates with
  // the newly computed Q, accretes twice, or resets an equal-rate clock.
  clock.anchorTimeS=cell.nowS;
  clock.ratePerS=found->totalRatePerS;
  clock.anchorOpticalDepth=clock.ratePerS*(when-cell.nowS);
  clock.deadlineS=when;
  clock.armed=true;
  clock.due=clock.anchorOpticalDepth==0;
  clock.paused=false;
  return A4::SetFixtureClock(&cell,key,clock);
}

bool Contains(const std::vector<std::uint64_t>& ids,std::uint64_t key) {
  return std::find(ids.begin(),ids.end(),key)!=ids.end();
}

bool ClockChange(Result& r,A4::Control control,std::ostringstream& table,
                 ControlLedger& ledger) {
  auto fixture=G1(r.seed,2);
  fixture.config.control=control;
  A4::Cell cell;
  if (!Initialize(r,fixture,cell)) return false;
  if (!InstallDeadline(cell,1,1) || !InstallDeadline(cell,2,4))
    throw std::runtime_error("cannot establish FWE20 deterministic clocks");
  const auto bBefore=cell.particles[1].clock;
  const auto aPrepared=cell.particles[0].branchPreparations[0];
  const auto bPrepared=cell.particles[1].branchPreparations[0];
  const auto before=cell;
  const auto event=A4::Advance(&cell,1);
  if (!Accepted(r,event,"FWE20 shared-bin firing")) return false;
  if (!event.jumped) return false;
  ledger.Observe(before,cell,event);
  if (event.particleKey!=1 || event.timeS!=1) return false;
  // Subtract the old integrated hazard before computing the deadline
  // from the new rates: tau_res=tau_old-Q_old*(t_A-t_anchor),
  // t_deadline=t_A+tau_res/Q_new. K1 must keep B's stale clock instead.
  const auto residual=bBefore.anchorOpticalDepth-bBefore.ratePerS*(event.timeS-bBefore.anchorTimeS);
  const auto& b=cell.particles[1];
  const auto coeff=DiffusionDrift(cell.spectrum,fixture.plus,b.branches[0].wavePitch,
                                 cell.spectrum.magneticEnergyJ[1][0],0);
  const auto independent=StencilRates(coeff,coeff,PitchStep,PitchStep);
  const auto deadline=event.timeS+residual/(independent[0]+independent[1]);
  const auto discrepancy=RelativeError(b.clock.deadlineS,deadline);
  table << "deadline," << static_cast<unsigned>(control) << ',' << event.timeS << ','
        << b.clock.deadlineS << ',' << deadline << ',' << discrepancy << '\n';
  if (control==A4::Control::StaleSharedRates) {
    return SameClock(b.clock,bBefore) && b.branchPreparations[0]==bPrepared
        && !Contains(event.reratedKeys,2) && std::isfinite(discrepancy) && discrepancy>RateTolerance;
  }
  return Contains(event.reratedKeys,2)
      && std::count(event.reratedKeys.begin(),event.reratedKeys.end(),1)==0
      && std::count(event.reratedKeys.begin(),event.reratedKeys.end(),2)==1
      && cell.particles[0].branchPreparations[0]==aPrepared+1
      && b.branchPreparations[0]==bPrepared+1
      && RelativeError(b.clock.anchorOpticalDepth,residual)<=RateTolerance
      && discrepancy<=RateTolerance;
}

double FirstGridMark(std::uint64_t seed,std::uint64_t key) {
  // On initialization the first keyed uniform draws Exp(1) optical depth;
  // the second draw would select the mark when that threshold expires.
  Transport::KeyedRandomStream random(seed,key,A4::OperatorId,0);
  (void)random.UniformOpen01();
  return random.UniformOpen01();
}

std::uint64_t Witness(std::uint64_t seed,long double lo,long double hi,
                      std::uint64_t defaultKey=0) {
  if (!(lo<hi)) throw std::runtime_error("FWE20 witness has an empty mark interval");
  if (seed==DefaultSeed && defaultKey!=0) {
    const double u=FirstGridMark(seed,defaultKey);
    if (!(u>lo && u<hi)) throw std::runtime_error("frozen FWE20 key has left its mark interval");
    return defaultKey;
  }
  for (std::uint64_t key=2;key<1000000;++key) {
    const double u=FirstGridMark(seed,key);
    if (u>lo && u<hi) return key;
  }
  throw std::runtime_error("FWE20 witness search did not find a valid keyed mark");
}

std::array<long double,5> Cumulative(const Ref::FixtureReferenceRow& reference) {
  std::array<long double,5> result{};
  for (unsigned i=0;i<4;++i)
    result[i+1]=result[i]+static_cast<long double>(reference.marks[i])/reference.totalRate;
  result[4]=1;
  return result;
}

bool MarkChange(Result& r,A4::Control control,std::ostringstream& table,ControlLedger& ledger) {
  // The bin debit makes the two branches redistribute the same upcoming
  // mark. A uniform strictly between the pre/post branch probabilities
  // chooses opposite branches even though the event threshold is unchanged.
  auto fixture=EdgeStudy(r.seed);
  const auto old=Cumulative(Ref::FEdgeBeforeE1B)[2];
  const auto current=Cumulative(Ref::FEdgeAfterE1B)[2];
  const auto key=Witness(r.seed,std::min(old,current),std::max(old,current),Ref::FWE20Keys[2]);
  const auto uniform=FirstGridMark(r.seed,key);
  fixture.input[1].key=key;
  fixture.config.control=control;
  A4::Cell candidate;
  if (!Initialize(r,fixture,candidate)) return false;
  if (!InstallDeadline(candidate,1,10) || !InstallDeadline(candidate,key,1))
    throw std::runtime_error("cannot install FWE20 mark expiry witness");
  auto before=candidate;
  const auto debit=A4::Force(&candidate,1,Mark::PlusPlus);
  if (!Accepted(r,debit,"FWE20 pre-mark debit") || !debit.jumped) return false;
  ledger.Observe(before,candidate,debit);
  if (debit.particleKey!=1 || debit.mark!=Mark::PlusPlus || debit.timeS!=before.nowS) return false;
  const auto expires=candidate.particles[1].clock.deadlineS;
  before=candidate;
  const auto event=A4::Advance(&candidate,expires);
  if (!Accepted(r,event,"FWE20 drawn mark") || !event.jumped) return false;
  ledger.Observe(before,candidate,event);
  table << "mark," << static_cast<unsigned>(control) << ',' << uniform << ',' << old << ','
        << current << ',' << static_cast<unsigned>(event.mark) << '\n';
  const auto actual=static_cast<unsigned>(event.mark);
  if (event.particleKey!=key || event.timeS!=expires || actual>=4) return false;
  const bool along=actual<2;
  if (control==A4::Control::PrematureMark) return along==(uniform<old) && along!=(uniform<current);
  return along==(uniform<current);
}

bool DirectionMark(Result& r,std::ostringstream& table) {
  auto fixture=EdgeStudy(r.seed);
  const auto c=Cumulative(Ref::FEdgeBeforeE1B);
  const auto swapped=c[2]+c[4]-c[3];
  const std::array<std::pair<long double,long double>,2> intervals{{
      {0,std::min(c[1],c[2]-c[1])},{c[2],std::min(c[3],swapped)}}};
  bool valid=true;
  for (unsigned i=0;i<2;++i) {
    const auto key=Witness(r.seed,intervals[i].first,intervals[i].second,Ref::FWE20Keys[i]);
    fixture.input[1].key=key;
    A4::Cell cell;
    if (!Initialize(r,fixture,cell)) return false;
    if (!InstallDeadline(cell,1,10) || !InstallDeadline(cell,key,1))
      throw std::runtime_error("cannot install FWE20 full direction deadline");
    const auto fired=A4::Advance(&cell,1);
    if (!Accepted(r,fired,"FWE20 order-sensitive mark")) return false;
    table << "direction," << i << ',' << key << ',' << FirstGridMark(r.seed,key) << ','
          << static_cast<unsigned>(fired.mark) << ',' << 2*i << '\n';
    valid=valid && fired.jumped && fired.particleKey==key && fired.timeS==1
        && static_cast<unsigned>(fired.mark)==2*i;
  }
  return valid;
}

bool OtherOrbitControl(Result& r,A4::Control control,std::ostringstream& table,ControlLedger& ledger) {
  auto fixture=TreeStudy(r.seed,1);
  fixture.config.control=control;
  A4::Cell cell;
  if (!Initialize(r,fixture,cell)) return false;
  const auto before=cell;
  const auto fired=A4::Force(&cell,1,Mark::PlusPlus);
  if (!Accepted(r,fired,"FWE20 other-orbit witness") || !fired.jumped) return false;
  ledger.Observe(before,cell,fired);
  if (fired.particleKey!=1 || fired.mark!=Mark::PlusPlus || fired.timeS!=before.nowS) return false;
  const auto& p=cell.particles.front();
  const auto independent=IndependentOrbit(cell.spectrum,RC::Branch::AgainstB,p.particle);
  const auto error=AuditRates(cell,p,1,independent);
  const bool expectStale=control==A4::Control::StaleOtherOrbit;
  table << "other_orbit," << static_cast<unsigned>(control) << ',' << error.relative
        << ',' << ledger.largest << ',' << RateTolerance << ",1\n";
  // This populated two-mark witness measures a finite rate mismatch. FWE17
  // still checks exact-zero support independently across its broader fixtures.
  if (!std::isfinite(error.relative)) return false;
  if (!expectStale) Bound(r,"unmodified_other_orbit_rate_relative_error",error.relative,RateTolerance,"1");
  return expectStale ? error.relative>RateTolerance : error.relative<=RateTolerance;
}

void RecordControlLedger(Result& result,std::ostringstream& table,unsigned control,
                         const ControlLedger& ledger) {
  const auto name="K"+std::to_string(control)+"_ledger";
  Check(result,name+"_audited_committed_events",ledger.events>0);
  Bound(result,name+"_max_fraction_of_bound",ledger.largest,1,"1");
  table << "ledger," << control << ',' << ledger.events << ',' << ledger.largest << ",1,0\n";
}

Result Controls() {
  auto result=StartResult("negative scheduling controls have deterministic and statistical detectors",20);
  auto table=Evidence();
  table << "case,variant,metric1,metric2,metric3,metric4\n";
  std::array<ControlLedger,4> ledgers;
  ControlLedger unmodified;
  Check(result,"unmodified_rerating_residual_and_deadline",
        ClockChange(result,A4::Control::None,table,unmodified));
  Check(result,"K1_stale_rate_rejected_deterministically",
        ClockChange(result,A4::Control::StaleSharedRates,table,ledgers[0]));
  Check(result,"unmodified_selects_branch_at_expiry",MarkChange(result,A4::Control::None,table,unmodified));
  Check(result,"K2_premature_mark_rejected",MarkChange(result,A4::Control::PrematureMark,table,ledgers[1]));
  Bound(result,"unmodified_clock_and_mark_ledger_fraction",unmodified.largest,1,"1");
  Check(result,"full_direction_mark_order",DirectionMark(result,table));
  ControlLedger unmodifiedOrbit;
  Check(result,"unmodified_other_orbit_rate_identity",
        OtherOrbitControl(result,A4::Control::None,table,unmodifiedOrbit));
  Bound(result,"unmodified_other_orbit_ledger_fraction",unmodifiedOrbit.largest,1,"1");
  Check(result,"K4_stale_other_orbit_rejected",
        OtherOrbitControl(result,A4::Control::StaleOtherOrbit,table,ledgers[3]));

  const auto g1=SampleG1(result,2,Ref::G1N2TimesS,A4::Control::StaleSharedRates,&ledgers[0]);
  const auto g1z=ScoreG1(g1,std::begin(Ref::G1N2),std::end(Ref::G1N2),nullptr,2);
  Check(result,"K1_stale_rate_rejected_by_master_equation",g1.completed && std::isfinite(g1z) && g1z>6);
  const auto g2=SampleTree(result,1,6,Ref::G2TimeS,
      std::begin(Ref::G2),std::end(Ref::G2),A4::Control::SingleBranchClock,&ledgers[2]);
  const auto g2z=ScoreTree(g2,std::begin(Ref::G2),std::end(Ref::G2),1,6,Ref::G2Overflow,nullptr);
  Check(result,"K3_single_branch_clock_rejected_by_exact_tree",g2.completed && std::isfinite(g2z) && g2z>6);
  table << "statistics,1," << g1z << ",6,0,0\nstatistics,3," << g2z << ",6,0,0\n";
  for (std::size_t i=0;i<ledgers.size();++i) RecordControlLedger(result,table,i+1,ledgers[i]);
  Publish(result,"FWE20.csv",table);
  return result;
}

bool SameEvent(const A4::Outcome& a,const A4::Outcome& b) {
  auto x=Evidence(),y=Evidence();
  x << std::hexfloat;
  y << std::hexfloat;
  const auto write=[](std::ostream& out,const A4::Outcome& e) {
    out << e.timeS << ',' << e.particleKey << ',' << static_cast<unsigned>(e.mark)
        << ',' << e.jumped << ';';
    for (const auto key:e.reratedKeys) out << key << ',';
    Encode(out,e.transfer);
  };
  write(x,a);
  write(y,b);
  return x.str()==y.str();
}

bool Replay(Result& r,A4::Control control,std::ostringstream& table) {
  auto fixture=TreeStudy(r.seed,64,64,true,128);
  fixture.config.control=control;
  // Smaller steps keep the 64-reader replay away from physical boundaries
  // during 2048 events. Sharp boundaries and stops are covered separately.
  for (auto& p:fixture.input) p.maximumPitchStep=1.0/256;
  A4::Cell original, restored;
  if (!Initialize(r,fixture,original)) return false;
  std::reverse(fixture.input.begin(),fixture.input.end());
  if (!Initialize(r,fixture,restored)) return false;
  for (unsigned i=0;i<2048;++i) {
    const auto expected=A4::Advance(&original,FullEvent);
    if (!Accepted(r,expected,"FWE21 uninterrupted replay")) return false;
    if (!expected.jumped) return false;
    // Cut before the next event and copy the complete private cell through
    // a separate storage owner. A cut changes no anchored hazard or RNG.
    const auto half=(restored.nowS+expected.timeS)/2;
    const auto stopped=A4::Advance(&restored,half);
    if (!Accepted(r,stopped,"FWE21 off-event cut")) return false;
    if (stopped.jumped) return false;
    A4::Cell checkpoint=restored;
    restored=std::move(checkpoint);
    const auto observed=A4::Advance(&restored,expected.timeS);
    if (!Accepted(r,observed,"FWE21 restore")) return false;
    if (!SameEvent(expected,observed)) return false;
  }
  const bool same=StateRecord(original)==StateRecord(restored);
  table << "replay," << static_cast<unsigned>(control) << ",2048," << same << '\n';
  return same;
}

bool BranchStop(Result& r,A4::Control control,std::ostringstream& table) {
  auto fixture=EdgeStudy(r.seed);
  fixture.config.control=control;
  A4::Cell cell;
  if (!Initialize(r,fixture,cell)) return false;
  const auto force=[](A4::Cell& target,unsigned event) {
    const auto& step=Ref::FEdgeStopSequence[event];
    return A4::Force(&target,step[0],static_cast<Mark>(step[1]));
  };
  const auto e1=force(cell,0);
  if (!Accepted(r,e1,"FWE21 branch-local stop")) return false;
  const auto& a1=cell.particles[0];
  const bool one=e1.jumped && a1.branches[0].activity==A4::BranchActivity::Stopped
      && a1.branches[0].readBins.empty() && a1.ratesPerS[0]==0 && a1.ratesPerS[1]==0
      && a1.clock.armed && !a1.clock.paused && a1.eventIndex==1
      && FrozenFixtureError(a1,Ref::FEdgeAfterE1A)<=RateTolerance
      && FrozenFixtureError(cell.particles[1],Ref::FEdgeAfterE1B)<=RateTolerance;
  if (!one) return false;

  // Each accepted event starts its next keyed threshold. A forced mark
  // consumed no mark uniform, so exactly one draw belongs to index 1.
  auto expected1=Transport::KeyedRandomStream(r.seed,1,A4::OperatorId,1);
  (void)expected1.UniformOpen01();
  const bool once=SameStream(a1.random,expected1.SaveState());
  A4::Cell saved=cell;
  const auto e2=force(cell,1);
  const auto e2Restart=force(saved,1);
  if (!Accepted(r,e2,"FWE21 live other-branch draw") ||
      !Accepted(r,e2Restart,"FWE21 restore at first stop")) return false;
  const auto& a2=cell.particles[0];
  const bool two=e2.jumped && static_cast<unsigned>(e2.mark)>=2
      && a2.branches[0].activity==A4::BranchActivity::Stopped
      && a2.eventIndex==2 && SameEvent(e2,e2Restart) && StateRecord(saved)==StateRecord(cell);
  const auto& expected=e2.mark==Mark::MinusPlus ? Ref::FEdgeAfterE2MinusPlus :
                                                 Ref::FEdgeAfterE2MinusMinus;
  const bool rate=FrozenFixtureError(a2,expected)<=RateTolerance;
  const auto oldClock=a2.clock;
  auto expected2=Transport::KeyedRandomStream(r.seed,1,A4::OperatorId,2);
  (void)expected2.UniformOpen01();
  const bool onceAgain=SameStream(a2.random,expected2.SaveState());
  const auto e3=force(cell,2);
  const auto e3Restart=force(saved,2);
  if (!Accepted(r,e3,"FWE21 B returns energy to the plus bin") ||
      !Accepted(r,e3Restart,"FWE21 restore after opposite mark")) return false;
  const bool three=e3.jumped && !Contains(e3.reratedKeys,1)
      && SameClock(cell.particles[0].clock,oldClock)
      && StateRecord(saved)==StateRecord(cell);
  // Continue both histories one event at a time. A may still fire on minus,
  // but its stopped plus branch never re-enters the mark or dependency set.
  bool continuation=true;
  constexpr long double horizonS=Ref::FEdgeContinuationHorizonS;
  for (unsigned i=0;i<EventLimit;++i) {
    const auto natural=A4::Advance(&cell,horizonS);
    if (!Accepted(r,natural,"FWE21 stop continuation")) return false;
    A4::Cell checkpoint=saved;
    saved=std::move(checkpoint);
    const auto restart=A4::Advance(&saved,natural.jumped?natural.timeS:horizonS);
    if (!Accepted(r,restart,"FWE21 continuation checkpoint")) return false;
    continuation=continuation && SameEvent(natural,restart)
        && (!natural.jumped || natural.particleKey!=1 || static_cast<unsigned>(natural.mark)>=2);
    if (!natural.jumped) break;
  }
  continuation=continuation && StateRecord(saved)==StateRecord(cell);
  table << "stops," << static_cast<unsigned>(control) << ',' << once << ',' << onceAgain << '\n';
  return one && two && three && rate && continuation && once && onceAgain;
}

bool EqualRateClock(Result& r,std::ostringstream& table) {
  A4::Cell cell;
  if (!Initialize(r,EqualTotalStudy(r.seed),cell)) return false;
  const auto before=cell.particles[1];
  const auto half=std::min(cell.particles[0].clock.deadlineS,before.clock.deadlineS)/2;
  const auto cut=A4::Advance(&cell,half);
  if (!Accepted(r,cut,"FWE21 equal-total cut") || cut.jumped) return false;
  const auto event=A4::Force(&cell,1,Mark::PlusPlus);
  if (!Accepted(r,event,"FWE21 equal-total bin debit")) return false;
  const auto& after=cell.particles[1];
  // Q=((q_0+q_1)+q_2)+q_3 in long double. The witness tests exact
  // equality at the precision used by the clock, including the sum order.
  const auto clockTotal=[](const A4::ParticleState& p) {
    const auto& q=p.ratesPerS;
    return ((q[0]+q[1])+q[2])+q[3];
  };
  const bool fixture=event.jumped && event.timeS!=before.clock.anchorTimeS
      && Contains(event.reratedKeys,2) && after.ratesPerS[0]!=before.ratesPerS[0]
      && clockTotal(before)==before.totalRatePerS && clockTotal(after)==after.totalRatePerS
      && after.totalRatePerS==before.totalRatePerS;
  if (!fixture) {
    r.message="FWE21 F-ulp preconditions not met by represented fixture";
    r.status=Status::Error;
    return false;
  }
  table << "equal_total," << before.totalRatePerS << ',' << after.totalRatePerS
        << ',' << event.timeS << '\n';
  return SameClock(before.clock,after.clock);
}

bool DueCases(Result& r,std::ostringstream& table) {
  // Equal stored deadlines force key-order ties regardless of an optical
  // depth recomputation. A depletion can suspend one tied particle without
  // preventing a later, independent reader from firing.
  auto fixture=G1(r.seed,2);
  A4::Cell live;
  if (!Initialize(r,fixture,live)) return false;
  const auto waitingRate=live.particles[1].totalRatePerS;
  long double time=0;
  // Find one represented (tau,Q,t) with tau/Q=t after rounding, while
  // evaluating tau-Q*t leaves a positive residual. This deliberately
  // distinguishes the stored deadline contract from a residual-only tie.
  for (unsigned i=1; i<128 && time==0; ++i) {
    const auto candidate=1+i/128.0L;
    const auto depth=waitingRate*candidate;
    if (depth/waitingRate==candidate && std::fma(-waitingRate,candidate,depth)>0)
      time=candidate;
  }
  if (time==0 || !InstallDeadline(live,1,time) || !InstallDeadline(live,2,time))
    throw std::runtime_error("cannot declare FWE21 tied positive clocks");
  if (!(A4::ResidualDepth(live.particles[1].clock,time)>0))
    throw std::runtime_error("FWE21 tied residual witness is not strictly positive");
  const auto first=A4::Advance(&live,time);
  if (!Accepted(r,first,"FWE21 first positive tie")) return false;
  const auto& tie=live.particles[1].clock;
  bool valid=first.jumped && first.particleKey==1 && first.timeS==time
      && tie.due && !tie.paused && tie.anchorOpticalDepth==0;
  // Save the due state at the outer cut. Resume it at the same cutoff.
  A4::Cell restored=live;
  const auto second=A4::Advance(&live,time), next=A4::Advance(&restored,time);
  if (!Accepted(r,second,"FWE21 second positive tie") ||
      !Accepted(r,next,"FWE21 restore due record")) return false;
  valid=valid && second.jumped && second.particleKey==2 && second.timeS==time
      && SameEvent(second,next) && StateRecord(live)==StateRecord(restored);

  A4::Cell negative;
  if (!Initialize(r,fixture,negative)) return false;
  if (!InstallDeadline(negative,1,1) || !InstallDeadline(negative,2,1))
    throw std::runtime_error("cannot declare underflowed residual witness");
  auto laterClock=negative.particles[1].clock;
  laterClock.anchorOpticalDepth=std::nextafter(laterClock.anchorOpticalDepth,0.0L);
  laterClock.deadlineS=std::nextafter(1.0L,FullEvent);
  if (!(A4::ResidualDepth(laterClock,1)<0) || !A4::SetFixtureClock(&negative,2,laterClock))
    throw std::runtime_error("FWE21 should retain a negative rounded residual before re-rating");
  const auto negativeFirst=A4::Advance(&negative,1);
  if (!Accepted(r,negativeFirst,"FWE21 rounded nonpositive residual")) return false;
  valid=valid && negativeFirst.jumped && negativeFirst.particleKey==1
      && negative.particles[1].clock.due && negative.particles[1].clock.anchorOpticalDepth==0;

  const auto plus=RC::Branch::AlongB, minus=RC::Branch::AgainstB;
  const auto right=RC::Helicity::Right;
  const auto plusQuantum=Constraint(fixture.plus,Weight)*PitchStep;
  SetBudget(fixture,plus,right,0,plusQuantum);
  SetBudget(fixture,minus,right,0,8*std::fabs(Constraint(fixture.minus,Weight))*PitchStep);
  const auto coeff=DiffusionDrift(fixture.config.spectrum,fixture.plus,.5,
                                  static_cast<double>(plusQuantum),0);
  const auto rates=StencilRates(coeff,coeff,PitchStep,PitchStep);
  const auto key=Witness(r.seed,rates[0]/(rates[0]+rates[1]),1);
  fixture.input[0].key=key;
  fixture.input[1].key=key+1;
  auto unaffected=Input(key+2);
  unaffected.enabled[0]=false;
  Pin(unaffected,minus,.5);
  fixture.input.push_back(unaffected);
  A4::Cell depleted;
  if (!Initialize(r,fixture,depleted)) return false;
  if (!InstallDeadline(depleted,key,1) || !InstallDeadline(depleted,key+1,1)
      || !InstallDeadline(depleted,key+2,2))
    throw std::runtime_error("cannot declare FWE21 depleted tie and later deadline");
  const auto drained=A4::Advance(&depleted,1);
  if (!Accepted(r,drained,"FWE21 zero-rate tie on depletion")) return false;
  const auto& paused=depleted.particles[1].clock;
  valid=valid && drained.jumped && drained.particleKey==key && drained.mark==Mark::PlusPlus
      && drained.transfer.depletion && paused.due && paused.paused;
  const auto later=A4::Advance(&depleted,2);
  if (!Accepted(r,later,"FWE21 later deadline with paused due reader")) return false;
  valid=valid && later.jumped && later.particleKey==key+2 && later.timeS==2
      && depleted.particles[1].clock.due && depleted.particles[1].clock.paused;
  table << "ties," << first.timeS << ',' << second.timeS << ',' << later.timeS << '\n';
  return valid;
}

bool StopsDrawNoDepth(Result& r) {
  auto study=G1(r.seed,2);
  Pin(study.input[0],RC::Branch::AlongB,.75-PitchStep);
  A4::Cell cell;
  if (!Initialize(r,study,cell)) return false;
  const auto stopped=A4::Force(&cell,1,Mark::PlusPlus);
  if (!Accepted(r,stopped,"FWE21 one-branch absorbing stop")) return false;
  const auto& p=cell.particles[0];
  Transport::KeyedRandomStream expected(r.seed,1,A4::OperatorId,1);
  return stopped.jumped && p.branches[0].activity==A4::BranchActivity::Stopped
      && !p.clock.armed && p.clock.anchorOpticalDepth==0 && SameStream(expected.SaveState(),p.random);
}

Result ReplayAndStops() {
  auto result=StartResult("clock and branch state reproduce across cuts and restores",21);
  auto table=Evidence();
  table << "case,value1,value2,value3\n";
  Check(result,"replay_cuts_restart_and_permutation",Replay(result,A4::Control::None,table));
  Check(result,"K5_input_order_detected",!Replay(result,A4::Control::OrderDependentRandom,table));
  Check(result,"tied_due_positive_and_due_paused",DueCases(result,table));
  Check(result,"live_particle_after_branch_stop",BranchStop(result,A4::Control::None,table));
  Check(result,"K7_branch_stop_is_not_particle_absorption",
        !BranchStop(result,A4::Control::StopAbsorbsParticle,table));
  const bool equal=EqualRateClock(result,table);
  if (result.status!=Status::Error)
    Check(result,"unchanged_rate_keeps_clock_bits",equal);
  Check(result,"one_branch_absorption_consumes_no_depth",StopsDrawNoDepth(result));
  Publish(result,"FWE21.csv",table);
  return result;
}

struct Moments {
  long double mean=0,variance=0,fourth=0;
  unsigned zeros=0;
};

Moments Describe(const std::vector<long double>& samples) {
  Moments result;
  for (const auto x:samples) {
    result.mean+=x;
    result.zeros+=x==0;
  }
  result.mean/=samples.size();
  // Center on the sample's own mean before accumulating powers. For the
  // sample variance the denominator is R-1; mu_4 reports the central
  // fourth moment with denominator R, consistent with the reference.
  for (const auto x:samples) {
    const auto square=(x-result.mean)*(x-result.mean);
    result.variance+=square;
    result.fourth+=square*square;
  }
  result.variance/=samples.size()-1;
  result.fourth/=samples.size();
  return result;
}

long double VarianceStandardError(long double variance,long double fourth,unsigned count) {
  // Exact iid fourth-moment identity for unbiased s^2:
  // Var(s^2)=[mu4 - sigma^4 (R-3)/(R-1)]/R. The formula includes
  // the depletion atom and therefore uses no Gaussian/chi-square model.
  return std::sqrt(std::max(0.0L,(fourth-variance*variance*(count-3.0L)/(count-1))/count));
}

long double BinomialCdf(unsigned k,unsigned n,long double p) {
  if (k>=n || p==0) return 1;
  if (p==1) return 0;
  long double cdf=0;
  for (unsigned j=0;j<=k;++j) {
    const auto logarithm=std::lgamma(n+1.0L)-std::lgamma(j+1.0L)-std::lgamma(n-j+1.0L)
        +j*std::log(p)+(n-j)*std::log1p(-p);
    cdf+=std::exp(logarithm);
  }
  return std::min(1.0L,cdf);
}

std::array<long double,2> DepletionInterval(unsigned n,unsigned k) {
  // Clopper-Pearson 95% interval by inversion of the exact binomial tails.
  // k=0/n takes the closed boundary value. No finite count is ever treated
  // as an exactly known probability of depletion.
  constexpr long double tail=.025L;
  const auto solve=[&](unsigned count,long double cdf) {
    long double lo=0, hi=1;
    for (unsigned i=0;i<80;++i) {
      const auto mid=(lo+hi)/2;
      if (BinomialCdf(count,n,mid)>cdf) lo=mid;
      else hi=mid;
    }
    return (lo+hi)/2;
  };
  return {{k==0 ? 0 : solve(k-1,1-tail),k==n ? 1 : solve(k,tail)}};
}

bool ReferenceFileMatches(const std::string& path, const char* digest) {
  std::ifstream input(path,std::ios::binary);
  const std::string bytes{std::istreambuf_iterator<char>(input),std::istreambuf_iterator<char>()};
  return input && !input.bad() && AMPS::InputDigest::Sha256Hex(bytes)==digest;
}

std::string RoutineAssetError() {
  const char* root=std::getenv("SRCSEP_FWE_A4_ROUTINE_SOURCE_DIR");
  const std::string dir=root?root:SRCSEP_FWE_W1_SOURCE_DIR;
  if (!ReferenceFileMatches(dir+"/a4_routine_reference.json",Ref::RoutineRecordSha256))
    return "A4.8a routine reference record is missing or changed";
  for (const auto& source:Ref::RoutineReferenceSources) {
    if (!ReferenceFileMatches(dir+"/"+source.name,source.sha256))
      return std::string("A4.8a routine derivation source is missing or changed: ")+source.name;
  }
  return {};
}

std::string W1AssetError() {
  // Verify exact bytes against compiled digests. An environment override
  // may locate an archive or source directory, but cannot vouch for it.
  const char* sourceDir=std::getenv("SRCSEP_FWE22_SOURCE_DIR");
  if (!sourceDir) sourceDir=SRCSEP_FWE_W1_SOURCE_DIR;
  const char* evidenceDir=std::getenv("SRCSEP_FWE22_REFERENCE_DIR");
  for (const auto& file:Ref::W1ReferenceFiles) {
    const char* root=file.fromEvidenceDirectory?evidenceDir:sourceDir;
    const std::string path=root?std::string(root)+"/"+file.relativePath:"";
    if (!ReferenceFileMatches(path,file.sha256))
      return std::string("W1 reference asset is missing or changed: ")+file.relativePath;
  }
  return {};
}

using WeightSamples = std::array<std::vector<long double>,3>;

#ifdef SRCSEP_FWE22_SOURCE_WORKERS
constexpr unsigned WeightWorkers=SRCSEP_FWE22_SOURCE_WORKERS;
static_assert(WeightWorkers>=1 && WeightWorkers<=16,"invalid FWE22 standalone worker count");
#else
constexpr unsigned WeightWorkers=1;
#endif

// A replica has its own finite energy reservoir, particles and optical clocks.
// Its dimensionless observable omega = W/(a_tot h) is sampled at the three
// frozen times along ONE path. Parallelism is legal only between whole
// replicas. Splitting the times independently would destroy their joint law.
Result WeightRange(const Study& fixture,const Ref::W1ReferenceRow* ref,
    std::uint64_t seed,long double quantum,unsigned first,unsigned end,WeightSamples& sample) {
  Study study=fixture;
  Result state;
  state.status=Status::Pass;
  for (unsigned i=first;i<end;++i) {
    study.config.seed=ReplicaSeed(seed,i);
    A4::Cell cell;
    if (!Initialize(state,study,cell)) return state;
    for (unsigned t=0;t<3;++t) {
      if (!FinishPath(state,cell,ref[t].timeS)) return state;
      const auto& b=cell.budgets[1][0];
      sample[t][i]=(b.hiJ+b.loJ)/quantum;
    }
  }
  return state;
}

bool WeightEnsemble(Result& result,const Ref::W1ReferenceRow* ref,unsigned count,
    unsigned workers,WeightSamples& sample) {
  const auto fixture=G1(result.seed,ref->particles,true);
  const long double quantum=Constraint(fixture.plus,Weight)*PitchStep;
  for (auto& column:sample) column.resize(count);
  // Resize first so adjacent worker ranges never reallocate the same vector.
  // Keep every sample in global replica order. Describe() then evaluates the
  // mean, variance and fourth central moment in exactly the serial order.
  const auto run=[&](unsigned first,unsigned end) {
    return WeightRange(fixture,ref,result.seed,quantum,first,end,sample);
  };
  const auto transfer=[&](const Result& state) {
    if (state.status==Status::Pass) return true;
    result.status=state.status;
    result.message=state.message;
    return false;
  };
#ifdef SRCSEP_FWE22_SOURCE_WORKERS
  if (workers>1) {
    workers=std::min(workers,count);
    std::vector<std::future<Result>> jobs;
    for (unsigned w=0;w<workers;++w) {
      // A worker exception is rethrown by get() on the registry thread,
      // preserving the normal ERROR path. A science/fixture failure is
      // returned in deterministic replica-range order, with its message.
      jobs.emplace_back(std::async(std::launch::async,run,count*w/workers,count*(w+1)/workers));
    }
    for (auto& job:jobs) if (!transfer(job.get())) return false;
    return true;
  }
#else
  (void)workers; // Native and ordinary source builds always execute serially.
#endif
  return transfer(run(0,count));
}

Result WeightConvergence() {
  auto result=StartResult("finite represented-weight convergence against independently frozen W1",22);
  auto table=Evidence();
  table << "particles,time_s,omega_mean,omega_variance,omega_fourth,zero_count,"
           "depletion_ci_lo,depletion_ci_hi,mean_z,variance_z\n";
  const auto assetError=W1AssetError();
  if (!assetError.empty()) {
    result.status=Status::Error;
    result.message=assetError;
    result.configuration.push_back("engine_sample=not_run");
    Publish(result,"FWE22.csv",table);
    return result;
  }
  result.configuration.push_back(std::string("reference_inputs_sha256=")+Ref::W1ReferenceInputsSha256);
  if (Ref::W1Status!=Ref::W1ReferenceStatus::Qualified) {
    // W1 is scored only after the independent exact survivor calibration
    // and preflight. Absence of the evidence is an infrastructure ERROR;
    // an evaluated reference gate that rejects the plan is a science FAIL.
    // Neither state permits the engine ensemble to run or a fallback width.
    result.status=Ref::W1Status==Ref::W1ReferenceStatus::Rejected?Status::Fail:Status::Error;
    result.message=Ref::W1ReferenceDiagnostic;
    result.configuration.push_back("engine_sample=not_run");
    result.configuration.push_back("reference_gate=independent_A4.8b");
    Publish(result,"FWE22.csv",table);
    return result;
  }
  constexpr unsigned ReferencePaths=65536;
  if (std::end(Ref::W1Reference)-std::begin(Ref::W1Reference)!=9)
    throw std::runtime_error("qualified W1 deck is missing checkpoints");
  for (unsigned group=0;group<3;++group) {
    const auto* ref=std::begin(Ref::W1Reference)+3*group;
    const unsigned n=ref->particles;
    if (n!=(group==0?8:group==1?32:128) || ref[1].particles!=n || ref[2].particles!=n)
      throw std::runtime_error("qualified W1 deck has incorrect size sequence");
    const unsigned replicas=n==8?32768:1024;
    WeightSamples sample;
    if (!WeightEnsemble(result,ref,replicas,WeightWorkers,sample)) break;
    for (unsigned t=0;t<3;++t) {
      const auto m=Describe(sample[t]);
      const auto exactOrSampleVar=n==8?ref[t].variance:m.variance;
      const auto exactOrSampleFourth=n==8?ref[t].fourthCentral:m.fourth;
      const auto eStd=VarianceStandardError(exactOrSampleVar,exactOrSampleFourth,replicas);
      const auto rStd=n==8?0:VarianceStandardError(ref[t].variance,ref[t].fourthCentral,ReferencePaths);
      const auto zMean=ZError(m.mean,ref[t].mean,std::sqrt(exactOrSampleVar/replicas+
                               (n==8?0:ref[t].variance/ReferencePaths)));
      const auto zVariance=ZError(n*m.variance,n*ref[t].variance,n*std::hypot(eStd,rStd));
      const auto ci=DepletionInterval(replicas,m.zeros);
      const auto label=std::to_string(n)+"_"+std::to_string(t);
      Bound(result,"omega_mean_z_"+label,zMean,6,"SE");
      Bound(result,"omega_N_variance_z_"+label,zVariance,6,"SE");
      table << n << ',' << ref[t].timeS << ',' << m.mean << ',' << m.variance
            << ',' << m.fourth << ',' << m.zeros << ',' << ci[0] << ',' << ci[1]
            << ',' << zMean << ',' << zVariance << '\n';
      if (n==8 && t==2) {
        Check(result,"N8_depletion_exact_two_sided_test",
            m.zeros>Ref::W1DepletionRejectThrough && m.zeros<Ref::W1DepletionRejectFrom);
        result.configuration.push_back("N8_depletion_reference="+std::to_string(Ref::W1DepletionProbability));
      }
    }
  }
  Publish(result,"FWE22.csv",table);
  return result;
}

bool RollbackWeakMark(Result& r,A4::Control control,std::ostringstream& table) {
  auto study=EdgeStudy(r.seed,true);
  study.config.control=control;
  A4::Cell cell;
  if (!Initialize(r,study,cell)) return false;
  const auto before=StateRecord(cell);
  const auto e=A4::Force(&cell,1,Mark::PlusPlus);
  const bool unchanged=StateRecord(cell)==before;
  table << "weak_mark," << static_cast<unsigned>(control) << ',' << e.particleKey << ','
        << static_cast<unsigned>(e.stage) << ',' << static_cast<unsigned>(e.status.code)
        << ',' << unchanged << '\n';
  return e.status.code==JumpCode::Unresolved && e.particleKey==2
      && e.branch==RC::Branch::AlongB && e.stage==A4::Stage::WaitingBranch
      && !e.jumped && unchanged==(control!=A4::Control::NonTransactional);
}

Result FailureTransactions() {
  auto result=StartResult("typed failures reject the entire private event",23);
  auto table=Evidence();
  table << "case,variant,particle,stage,status,unchanged\n";
  Check(result,"waiting_particle_failure_names_key_and_full_rollback",
        RollbackWeakMark(result,A4::Control::None,table));
  Check(result,"K6_nontransactional_waiting_failure_detected",
        RollbackWeakMark(result,A4::Control::NonTransactional,table));

  // A representable within-branch ratio can be unrepresentably small after
  // combining the four marks. Test both branch checks, then the A4 grid.
  const long double weak=std::ldexp(1.0L,-58);
  FWE::JumpRates first, second;
  first.minusPerS=first.plusPerS=weak;
  second.minusPerS=second.plusPerS=1;
  Check(result,"combined_four_mark_grid_detects_hidden_weak_branch",
      FWE::JumpMarkIsRepresentable(first) && FWE::JumpMarkIsRepresentable(second)
      && !A4::MarksRepresentable({{weak,weak,1,1}}));
  auto faint=Background(result.seed);
  const auto along=RC::Branch::AlongB,against=RC::Branch::AgainstB;
  const auto right=RC::Helicity::Right;
  // Make the negative propagation branch read a narrow k band with a
  // well-resolved pitch on both sides. Delta zeta ~ zeta Delta k/k;
  // W_minus = 16 |a_minus| Delta zeta gives representable per-jump
  // transfers even as its rate ~ W_minus/(Delta k Delta zeta^2)
  // dwarfs both marks of the other, broad branch.
  const auto kp=ResonanceScale(faint.config.spectrum,faint.plus);
  const auto km=ResonanceScale(faint.config.spectrum,faint.minus);
  const auto kres=km/faint.minus.initialWavePitch;
  const auto dk=std::ldexp(kres,-35);
  SetEdges(faint,{std::min(kp,km)/2,kres-dk,kres+dk,16*std::max(kp,km)});
  SetBudget(faint,along,right,2,8*Constraint(faint.plus,Weight)*PitchStep);
  SetBudget(faint,against,right,1,16*std::fabs(Constraint(faint.minus,Weight))
                                   *faint.minus.initialWavePitch*dk/kres);
  faint.input={Input(1)};
  bool individually=true;
  for (unsigned b=0;b<2;++b) {
    auto one=faint;
    one.input[0].enabled[1-b]=false;
    A4::Cell single;
    if (!Initialize(result,one,single)) { individually=false; break; }
    const auto& rates=single.particles[0].ratesPerS;
    if (!(rates[2*b]>0 && rates[2*b+1]>0 && A4::MarksRepresentable(rates))) {
      FixtureError(result,"FWE23 four-mark fixture lacks two individually representable marks in branch "
          +std::to_string(b));
      individually=false;
      break;
    }
  }
  if (individually) {
    A4::Cell proposal;
    if (Initialize(result,G1(result.seed,2),proposal)) {
      const auto original=StateRecord(proposal);
      const auto rejected=A4::Initialize(faint.config,faint.input,&proposal);
      const bool unchanged=StateRecord(proposal)==original;
      // Both rate combination and clock arming share the Clock stage. The
      // keyed-grid diagnostic identifies the rejection before a clock draw.
      Check(result,"unreachable_four_mark_guard_precedes_clock_draw_or_publish",
            rejected.status.code==JumpCode::Unresolved && rejected.stage==A4::Stage::Clock
            && rejected.status.message=="a positive combined mark is outside the keyed RNG grid"
            && rejected.particleKey==1 && !rejected.jumped && unchanged);
      table << "four_mark,0," << rejected.particleKey << ',' << static_cast<unsigned>(rejected.stage)
            << ',' << static_cast<unsigned>(rejected.status.code) << ',' << unchanged << '\n';
    }
  }
  A4::Cell cell;
  auto stop=TreeStudy(result.seed,1);
  stop.input[0].stops[1].upperStops=true;
  stop.input[0].stops[1].upperWavePitch=stop.minus.initialWavePitch+PitchStep/2;
  if (Initialize(result,stop,cell)) {
    const auto before=StateRecord(cell);
    const auto e=A4::Force(&cell,1,Mark::PlusPlus);
    const bool same=before==StateRecord(cell);
    Check(result,"crossing_an_unlatched_other_branch_stop_rolls_back",
          e.status.code==JumpCode::InvalidInput && e.particleKey==1
          && e.branch==RC::Branch::AgainstB && e.stage==A4::Stage::FiringBranch && !e.jumped && same);
    table << "cross_stop,0," << e.particleKey << ',' << static_cast<unsigned>(e.stage)
          << ',' << static_cast<unsigned>(e.status.code) << ',' << same << '\n';
  }

  auto inactive=TreeStudy(result.seed,1);
  SetBudget(inactive,RC::Branch::AlongB,RC::Helicity::Right,0,0);
  SetBudget(inactive,RC::Branch::AgainstB,RC::Helicity::Right,0,0);
  if (Initialize(result,inactive,cell)) {
    const auto& p=cell.particles.front();
    const auto clock=p.clock;
    const auto stream=p.random;
    const auto cut=A4::Advance(&cell,1);
    Check(result,"zero_hazard_keeps_pending_depth",
          cut.status.ok() && !cut.jumped && clock.paused
          && SameClock(clock,cell.particles.front().clock) && SameStream(stream,cell.particles.front().random));
  }

  // In a stimulated shared bin, exact W=0 disables its readers. They
  // retain residual depths but cease to compete for future deadlines.
  auto depletion=G1(result.seed,2);
  SetBudget(depletion,RC::Branch::AlongB,RC::Helicity::Right,0,
            Constraint(depletion.plus,Weight)*PitchStep);
  if (Initialize(result,depletion,cell)) {
    const auto residual=cell.particles[1].clock.anchorOpticalDepth;
    const auto e=A4::Force(&cell,1,Mark::PlusPlus);
    Check(result,"depleted_bin_pauses_every_live_reader",
        e.status.ok() && e.jumped && cell.spectrum.magneticEnergyJ[1][0]==0
        && cell.particles[0].clock.paused && cell.particles[1].clock.paused
        && cell.particles[1].clock.anchorOpticalDepth==residual);
  }
  Publish(result,"FWE23.csv",table);
  return result;
}

Descriptor Register(const char* id,const char* name,const char* description,
                    TestCallback callback,RuntimeClass runtime=RuntimeClass::Routine) {
  Descriptor d;
  d.id=id;
  d.name=name;
  d.description=description;
  d.group="FWE";
  d.initialization=InitializationLevel::None;
  d.supportedBuildModes="standalone C++11 and linked AMPS MPI callbacks";
  d.seedPolicy="TestSeed schema1; A4 operator key, fixed default 20261129";
  d.seedCapability=SeedCapability::Context;
  d.stateIsolation="private four-spectrum cell, complete anchored clocks, isolated rank-local evidence";
  d.runtime=runtime;
  d.repeatSupported=true;
  d.tags={"finite-wave-energy","controlled-verification","shared-wave-cell"};
  if (runtime==RuntimeClass::Extended) {
    d.callback=std::move(callback);
  } else {
    d.callback=[callback]() {
      // A4.8a is the independent routine freeze. W1's status can affect
      // FWE22 only. Rehash the exact routine record before every callback.
      const auto assetError=RoutineAssetError();
      if (!assetError.empty()) {
        Result blocked;
        blocked.status=Status::Error;
        blocked.message=assetError;
        blocked.configuration={"engine_sample=not_run","reference_gate=independent_A4.8a"};
        return blocked;
      }
      auto result=callback();
      result.configuration.push_back(std::string("routine_reference_sha256=")+Ref::RoutineRecordSha256);
      return result;
    };
  }
  return d;
}

} // namespace

#ifdef SRCSEP_FWE22_SOURCE_WORKERS
bool CheckWeightReplicaReplay(std::ostream& evidence) {
  // This bounded engineering check has no physics verdict of its own. It
  // exercises all ensemble sizes on an uneven partition, comparing every
  // checkpoint before aggregation. Only the full W1 ensemble scores FWE22.
  if (Ref::W1Status!=Ref::W1ReferenceStatus::Qualified || !W1AssetError().empty()) return false;
  auto result=StartResult("FWE22 replica scheduling replay",22);
  for (unsigned group=0;group<3;++group) {
    const auto* row=std::begin(Ref::W1Reference)+3*group;
    WeightSamples serial,parallel;
    const unsigned replicas=WeightWorkers+1;
    if (!WeightEnsemble(result,row,replicas,1,serial)
        || !WeightEnsemble(result,row,replicas,WeightWorkers,parallel)
        || serial!=parallel) return false;
    evidence << "serial/parallel exact checkpoint replay: N=" << row->particles
             << " replicas=" << replicas << " workers=" << WeightWorkers << '\n';
  }
  return true;
}
#endif

bool CheckSharedTargetHalving(std::ostream& evidence) {
  return SharedHalvingRegression(evidence);
}

std::vector<Descriptor> FiniteWaveA4Descriptors() {
  return {
    Register("FWE17","Finite-wave common phase and ledgers",
             "Verify independent Lorentz rebuilds, rates, helicity transitions and signed conserved transfers.",OrbitAndLedger),
    Register("FWE18","Finite-wave shared-bin lattice",
             "Check shared lattice law, exact depletion, precision and every re-rated generator entry.",SharedLattice),
    Register("FWE19","Finite-wave two-branch event trees",
             "Compare finite trees against visited rates, phase-space states and event-count laws.",EventTrees),
    Register("FWE20","Finite-wave scheduling controls",
             "Detect stale hazards and opposite or premature marks by their clocks and exact-law detectors.",Controls),
    Register("FWE21","Finite-wave cell clock replay",
             "Check ordinal ties, branch-local stops, unchanged rates and replay across cuts and persisted state.",ReplayAndStops),
    Register("FWE22","Finite-wave represented-weight convergence",
             "Require a qualified independent W1 preflight, then compare finite-weight ensembles.",
             WeightConvergence,RuntimeClass::Extended),
    Register("FWE23","Finite-wave shared cell rollback",
             "Verify precise failure source, exhausted-wave pausing and full transactional rollback.",FailureTransactions)
  };
}

} } // namespace SEP::Testing
