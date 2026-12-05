#include "sep_finite_wave_a4_engine.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <string>
#include <utility>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {
namespace A4 {
namespace {

constexpr long double NoDeadline = std::numeric_limits<long double>::infinity();
constexpr std::size_t NoIndex = std::numeric_limits<std::size_t>::max();
constexpr long double C = 299792458.0L; // SI speed of light [m/s].
constexpr long double Binary64Epsilon = std::numeric_limits<double>::epsilon();

std::size_t Index(RC::Branch branch) { return static_cast<std::size_t>(branch); }
RC::Branch BranchAt(std::size_t index) { return static_cast<RC::Branch>(index); }
std::size_t Polarization(RC::Branch branch, RC::Helicity helicity) {
  return 2 * Index(branch) + static_cast<std::size_t>(helicity);
}

bool Nonnegative(long double value) { return value >= 0 && std::isfinite(value); }
bool Positive(long double value) { return value > 0 && std::isfinite(value); }
bool KnownBranch(RC::Branch branch) { return Index(branch) < 2; }

JumpStatus Status(JumpCode code, const std::string& message) {
  JumpStatus result;
  result.code = code;
  result.message = message;
  return result;
}

JumpStatus FromTransport(const Transport::Status& status) {
  return Status(status.code == Transport::StatusCode::UnresolvedCoefficient
                    ? JumpCode::Unresolved : JumpCode::InvalidInput,
                status.message);
}

Outcome Failure(JumpStatus status, Stage stage, std::uint64_t key = 0,
                RC::Branch branch = RC::Branch::AlongB) {
  Outcome result;
  result.status = std::move(status);
  result.stage = stage;
  result.particleKey = key;
  result.branch = branch;
  return result;
}

bool KnownControl(Control control) {
  switch (control) {
    case Control::None:
    case Control::StaleSharedRates:
    case Control::PrematureMark:
    case Control::SingleBranchClock:
    case Control::StaleOtherOrbit:
    case Control::OrderDependentRandom:
    case Control::NonTransactional:
    case Control::StopAbsorbsParticle: return true;
  }
  return false;
}

std::size_t FindParticle(const Cell& cell, std::uint64_t key) {
  const auto found = std::lower_bound(cell.particles.begin(), cell.particles.end(), key,
      [](const ParticleState& particle, std::uint64_t sought) { return particle.input.key < sought; });
  return found != cell.particles.end() && found->input.key == key
      ? static_cast<std::size_t>(found - cell.particles.begin()) : NoIndex;
}

bool IsDeclaredStop(const MultiBinOptions& declaration, double pitch) {
  return (declaration.lowerStops && pitch == declaration.lowerWavePitch) ||
      (declaration.upperStops && pitch == declaration.upperWavePitch);
}

bool StrictlyInsideStops(const MultiBinOptions& declaration, double pitch) {
  return (!declaration.lowerStops || declaration.lowerWavePitch < pitch) &&
      (!declaration.upperStops || pitch < declaration.upperWavePitch);
}

bool AllEnabledBranchesStopped(const ParticleState& particle) {
  for (const auto& branch : particle.branches) {
    if (branch.activity != BranchActivity::Disabled && branch.activity != BranchActivity::Stopped) return false;
  }
  return true;
}

// Rebase the prepared A3 reader on W(zeta_current)=B. The two-term budget
// B is the physically shared quantity, whereas RC sees its single rounded
// magnetic energy W for the stimulated diffusion coefficient. A rebuilt
// orbit follows eq. (2.1); the firing orbit stays pinned by eq. (2.2).
JumpStatus PrepareBranch(const Cell& cell, ParticleState& particle,
                         std::size_t branchIndex, bool rebuildOrbit) {
  auto& branch = particle.branches[branchIndex];
  const auto kind = BranchAt(branchIndex);
  if (!particle.input.enabled[branchIndex]) return JumpStatus();
  auto& preparations=particle.branchPreparations[branchIndex];
  if (preparations==std::numeric_limits<std::uint64_t>::max())
    return Status(JumpCode::Unresolved, "branch preparation count overflow");
  ++preparations;
  const bool stopped = branch.activity == BranchActivity::Stopped;
  if (rebuildOrbit) {
    const auto orbit = RC::PrepareOrbit(cell.spectrum, kind, particle.particle);
    if (!orbit.status.ok()) return FromTransport(orbit.status);
    branch.orbit = orbit.orbit;
    branch.wavePitch = orbit.orbit.initialWavePitch;
  }
  branch.readBins.clear();
  branch.prepared = PreparedMultiBinStep();
  if (stopped) {
    branch.context = MultiBinContext();
    branch.state = MultiBinState();
    branch.prepared.status = Status(JumpCode::Absorbing, "validation branch stop is latched");
    return JumpStatus();
  }

  auto options = particle.input.stops[branchIndex];
  if (!StrictlyInsideStops(options, branch.wavePitch)) {
    return Status(JumpCode::InvalidInput, "unstopped branch would reach or cross a declared stop without its own event");
  }
  if (std::fabs(branch.wavePitch) == 1) {
    return Status(JumpCode::Unresolved, "field-aligned pitch requires a separate endpoint model");
  }
  options.helicity = (branch.orbit.chargeC > 0) == (branch.wavePitch > 0)
      ? RC::Helicity::Right : RC::Helicity::Left;
  options.maximumPitchStep = particle.input.maximumPitchStep;
  options.maximumHalvings = particle.input.maximumHalvings;
  options.particleWeight = particle.input.weight;
  options.sharedBudget = true;
  const auto polarization = Polarization(kind, options.helicity);
  auto& state = branch.state;
  state.wavePitch = branch.wavePitch;
  state.bins.resize(cell.spectrum.magneticEnergyJ[polarization].size());
  for (std::size_t i = 0; i < state.bins.size(); ++i) {
    auto& bin = state.bins[i];
    bin.magneticEnergyJ = cell.spectrum.magneticEnergyJ[polarization][i];
    bin.anchorWavePitch = state.wavePitch;
    bin.sharedBudget = cell.budgets[polarization][i];
    bin.anchorMagneticJ = bin.sharedBudget.hiJ;
  }
  // A context can be reused on the same pinned orbit. Depletion only
  // removes an occupied side and cannot activate a formerly empty region.
  if (rebuildOrbit || !branch.context.ready || branch.helicity != options.helicity) {
    branch.helicity = options.helicity;
    auto prepared = PrepareSupportOnOrbit(cell.spectrum, branch.orbit, options, state);
    if (!prepared.status.ok()) return prepared.status;
    if (prepared.status.code == JumpCode::Inactive || prepared.status.code == JumpCode::Absorbing) {
      branch.activity = BranchActivity::Inactive;
      branch.context = MultiBinContext();
      branch.prepared.status = Status(JumpCode::Inactive, "no occupied resonant side");
      return JumpStatus();
    }
    branch.context = std::move(prepared.context);
  }
  branch.prepared = PrepareMultiBinStep(branch.context, state);
  if (!branch.prepared.status.ok()) return branch.prepared.status;
  if (branch.prepared.status.code == JumpCode::Absorbing) {
    branch.activity = BranchActivity::Inactive;
    branch.prepared.status = Status(JumpCode::Inactive, "no occupied resonant side in the shared state");
    return JumpStatus();
  }
  branch.activity = BranchActivity::Active;
  const auto& prepared = branch.prepared;
  if (prepared.minusReadBin != NoIndex) branch.readBins.push_back(prepared.minusReadBin);
  if (prepared.plusReadBin != NoIndex && prepared.plusReadBin != prepared.minusReadBin) {
    branch.readBins.push_back(prepared.plusReadBin);
  }
  return JumpStatus();
}

long double Total(const std::array<long double, 4>& rates) {
  // Fix the sum order as well as the mark order for restart/replay.
  return ((rates[0] + rates[1]) + rates[2]) + rates[3];
}

std::array<long double, 5> Cumulative(const std::array<long double, 4>& rates,
                                      long double total) {
  std::array<long double, 5> boundaries{};
  long double prefix = 0;
  for (std::size_t i = 0; i < rates.size(); ++i) {
    prefix += rates[i];
    boundaries[i + 1] = prefix / total;
  }
  return boundaries;
}

Mark DrawMark(const std::array<long double, 4>& rates, double uniform) {
  const auto boundaries = Cumulative(rates, Total(rates));
  for (std::size_t mark = 0; mark < rates.size(); ++mark) {
    if (uniform >= boundaries[mark] && uniform < boundaries[mark + 1]) {
      return static_cast<Mark>(mark);
    }
  }
  return Mark::Drawn;
}

void PutRates(ParticleState& particle, std::size_t branch, const JumpRates& rates) {
  particle.ratesPerS[2 * branch] = rates.minusPerS;
  particle.ratesPerS[2 * branch + 1] = rates.plusPerS;
}

JumpStatus CombineRates(const Cell& cell, ParticleState& particle, std::size_t lastBranch) {
  for (std::size_t branch = 0; branch < 2; ++branch) {
    PutRates(particle, branch, particle.branches[branch].prepared.rates);
  }
  if (cell.control == Control::StaleOtherOrbit) {
    // K4 changes only the rates. Re-evaluate each active stale rate on
    // the phase from that branch's last own event. Targets stay staged on
    // the current orbits, so the control's signed transfer still closes.
    auto stale = particle;
    for (std::size_t branch = 0; branch < 2; ++branch) {
      auto& old = stale.branches[branch];
      if (!particle.input.enabled[branch] || old.activity == BranchActivity::Stopped) continue;
      old.orbit = particle.staleRateOrbits[branch];
      old.wavePitch = particle.staleRatePitches[branch];
      old.context = MultiBinContext();
      const auto status = PrepareBranch(cell, stale, branch, false);
      if (!status.ok()) return status;
      PutRates(particle, branch, old.prepared.rates);
    }
  }
  if (!MarksRepresentable(particle.ratesPerS)) {
    return Status(JumpCode::Unresolved, "a positive combined mark is outside the keyed RNG grid");
  }
  particle.totalRatePerS = cell.control == Control::SingleBranchClock
      ? particle.ratesPerS[2 * lastBranch] + particle.ratesPerS[2 * lastBranch + 1]
      : Total(particle.ratesPerS);
  return JumpStatus();
}

bool SetDeadline(Clock& clock, long double time, long double depth, long double rate) {
  if (!Nonnegative(depth) || !Nonnegative(rate)) return false;
  clock.armed = true;
  clock.anchorTimeS = time;
  clock.anchorOpticalDepth = depth;
  clock.ratePerS = rate;
  clock.paused = rate == 0;
  clock.due = depth == 0;
  clock.deadlineS = clock.due ? time : NoDeadline;
  if (!clock.paused && !clock.due) {
    clock.deadlineS = time + depth / rate;
    if (!std::isfinite(clock.deadlineS)) return false;
    if (clock.deadlineS <= time) {
      clock.due = true;
      clock.anchorOpticalDepth = 0;
      clock.deadlineS = time;
    }
  }
  return true;
}

JumpStatus ArmNext(const Cell& cell, ParticleState& particle, bool absorbs) {
  Transport::KeyedRandomStream random(cell.seed, particle.streamKey, OperatorId, particle.eventIndex);
  particle.prematureMark = Mark::Drawn;
  if (absorbs) {
    particle.clock = Clock();
    particle.clock.anchorTimeS = cell.nowS;
  } else {
    // P(tau>x)=exp(-x). The threshold is dimensionless and integrated
    // against the rate in plasma-frame s^-1. Only firings draw a new value.
    const long double depth = -std::log(static_cast<long double>(random.UniformOpen01()));
    if (!SetDeadline(particle.clock, cell.nowS, depth, particle.totalRatePerS)) {
      return Status(JumpCode::Unresolved, "new residual clock deadline is not representable");
    }
    if (cell.control == Control::PrematureMark && particle.totalRatePerS > 0) {
      particle.prematureMark = DrawMark(particle.ratesPerS, random.UniformOpen01());
    }
  }
  particle.random = random.SaveState();
  return JumpStatus();
}

JumpStatus RerateClock(ParticleState& particle, long double time) {
  auto& clock = particle.clock;
  if (!clock.armed) return JumpStatus();
  const long double rate = particle.totalRatePerS;
  if (clock.due || clock.deadlineS <= time) {
    // The recorded deadline controls a rounded tie even if recomputing
    // tau-Q(t-t_a) at that same time leaves a small positive residual.
    if (!SetDeadline(clock, time, 0, rate)) {
      return Status(JumpCode::Unresolved, "due clock has an invalid rate");
    }
  } else if (rate != clock.ratePerS) {
    const long double residual = ResidualDepth(clock, time);
    if (!std::isfinite(residual) ||
        !SetDeadline(clock, time, std::max(0.0L, residual), rate)) {
      return Status(JumpCode::Unresolved, "re-rated deadline is not representable");
    }
  }
  // A bitwise-equal total never reanchors a future clock, even when its
  // mark probabilities changed. This is essential under arbitrary cuts.
  return JumpStatus();
}

void IndexReaders(Cell& cell) {
  for (std::size_t array = 0; array < cell.readers.size(); ++array) {
    cell.readers[array].resize(cell.budgets[array].size());
    for (auto& bin : cell.readers[array]) bin.clear();
  }
  for (std::size_t i = 0; i < cell.particles.size(); ++i) {
    const auto& particle = cell.particles[i];
    for (std::size_t branch = 0; branch < 2; ++branch) {
      const auto& state = particle.branches[branch];
      const auto array = Polarization(BranchAt(branch), state.helicity);
      for (const auto bin : state.readBins) cell.readers[array][bin].push_back(i);
    }
  }
}

long double EnergyChangeJ(const RC::Particle& before, const RC::Particle& after) {
  // Subtract the two relativistic energies without subtracting known rest
  // energy or squaring the small change: Delta K = c Delta(p^2)/(H'+H),
  // H=hypot(mc, hypot(p_parallel,p_perp)). The stored common plasma-frame
  // phase point is authoritative, including the rounding of an orbit boost.
  const long double p = before.parallelMomentumKgMPerS, q = before.perpendicularMomentumKgMPerS;
  const long double pn = after.parallelMomentumKgMPerS, qn = after.perpendicularMomentumKgMPerS;
  const long double mc = before.massKg * C;
  return C * ((pn - p) * (pn + p) + (qn - q) * (qn + q)) /
      (std::hypot(mc, std::hypot(p, q)) + std::hypot(mc, std::hypot(pn, qn)));
}

bool AuditOtherInvariant(const RC::Orbit& previous, const RC::Orbit& rebuilt,
                         long double firingSpeed, const RC::Particle& before,
                         const RC::Particle& after) {
  // Eq. (2.3): Delta(E-u_other p_parallel) = 2 u_firing Delta p_parallel.
  // This comparison is on physical particles, so the statistical weight
  // only enters the cell ledger, not the single-particle invariant.
  const long double db = static_cast<long double>(after.parallelMomentumKgMPerS) -
      before.parallelMomentumKgMPerS;
  const long double expected = 2 * firingSpeed * db;
  const long double actual = static_cast<long double>(rebuilt.invariantJ) - previous.invariantJ;
  const long double bound = 128 * Binary64Epsilon * (std::fabs(previous.invariantJ) +
      std::fabs(rebuilt.invariantJ) + std::fabs(expected));
  return std::isfinite(actual) && std::fabs(actual - expected) <= bound;
}

JumpStatus RecordLedger(Cell& cell, const RC::Particle& before, const ParticleState& particle,
                        std::size_t branch, const OneBinTarget& target,
                        const Budget& oldBudget, double oldPitch, long double workPerPitch) {
  auto& ledger = cell.ledger;
  const long double u = cell.spectrum.alfvenSpeedMPerS;
  const long double deltaEnergy = particle.input.weight * EnergyChangeJ(before, particle.particle);
  const long double deltaMomentum = particle.input.weight *
      (static_cast<long double>(particle.particle.parallelMomentumKgMPerS) - before.parallelMomentumKgMPerS);
  // A3 audits the projected binary64 store independently. The cell's
  // invariants use the actual change of the authoritative two-term budget;
  // audit that expansion directly before rounding it for diagnostics.
  long double magnetic = 0;
  const auto budgetAudit = AuditSharedBudgetTransfer(oldBudget, target.sharedBudget,
      oldPitch, target.state.wavePitch, workPerPitch, target.depletion,
      target.depletionRoundoffBoundJ, &magnetic);
  if (!budgetAudit.ok()) return budgetAudit;
  const long double projectedMagnetic = target.actualMagneticChangeJ;
  const long double signedSpeed = branch == 0 ? u : -u;
  const long double dEnergyBound = target.totalEnergyRoundoffBoundJ;
  const long double dMomentumBound = target.canonicalPseudomomentumRoundoffBoundKgMPerS;
  if (!std::isfinite(deltaEnergy) || !std::isfinite(deltaMomentum) || !std::isfinite(magnetic) ||
      std::fabs(deltaEnergy + 2 * magnetic) > dEnergyBound ||
      std::fabs(deltaMomentum + 2 * magnetic / signedSpeed) > dMomentumBound ||
      std::fabs(deltaEnergy + 2 * projectedMagnetic) > dEnergyBound ||
      std::fabs(deltaMomentum + 2 * projectedMagnetic / signedSpeed) > dMomentumBound) {
    return Status(JumpCode::Unresolved, "common plasma-frame event exceeds its operand ledger bound");
  }
  ledger.particleEnergyChangeJ += deltaEnergy;
  ledger.particleParallelMomentumChangeKgMPerS += deltaMomentum;
  ledger.magneticChangeJ[branch] += magnetic;
  ledger.projectedMagneticChangeJ[branch] += projectedMagnetic;
  ledger.energyBoundJ += dEnergyBound;
  ledger.pseudomomentumBoundKgMPerS += dMomentumBound;
  // Eq. (2.5): waves carry 2W in energy and 2W/u_sigma in canonical
  // pseudomomentum. The background impulse receipt is deliberately separate.
  ledger.totalEnergyResidualJ = ledger.particleEnergyChangeJ +
      2 * (ledger.magneticChangeJ[0] + ledger.magneticChangeJ[1]);
  ledger.canonicalPseudomomentumResidualKgMPerS = ledger.particleParallelMomentumChangeKgMPerS +
      2 * (ledger.magneticChangeJ[0] - ledger.magneticChangeJ[1]) / u;
  ledger.backgroundParallelReceiptKgMPerS = -ledger.particleParallelMomentumChangeKgMPerS;
  // Eq. (2.6): Delta W_sigma = -(Delta K + sigma*v_A Delta P)/4.
  for (std::size_t i = 0; i < 2; ++i) {
    const long double signedSpeed = i == 0 ? u : -u;
    ledger.branchResidualJ[i] = ledger.magneticChangeJ[i] +
        (ledger.particleEnergyChangeJ + signedSpeed * ledger.particleParallelMomentumChangeKgMPerS) / 4;
    ledger.branchBoundJ[i] = (ledger.energyBoundJ + u * ledger.pseudomomentumBoundKgMPerS) / 4;
  }
  if (std::fabs(ledger.totalEnergyResidualJ) > ledger.energyBoundJ ||
      std::fabs(ledger.canonicalPseudomomentumResidualKgMPerS) > ledger.pseudomomentumBoundKgMPerS ||
      std::fabs(ledger.branchResidualJ[0]) > ledger.branchBoundJ[0] ||
      std::fabs(ledger.branchResidualJ[1]) > ledger.branchBoundJ[1]) {
    return Status(JumpCode::Unresolved, "accumulated wave and particle ledgers do not close within operand bounds");
  }
  return JumpStatus();
}

Outcome Fire(Cell& cell, std::size_t chosen, long double time, Mark request) {
  // Stage every observable component together, including RNG, pinned
  // orbits, exact budget tails and the dependency index. Returning early
  // normally leaves every original object untouched (A4 decision D5).
  Cell staged = cell;
  staged.nowS = time;
  auto& particle = staged.particles[chosen];
  const auto key = particle.input.key;
  if (staged.control == Control::StaleSharedRates) {
    // The deliberate K1 defect selected this deadline with the stale
    // hazard. Once its clock expires, the mark and target are evaluated
    // against the current occupied sides of both branches.
    for (std::size_t index = 0; index < 2; ++index) {
      const auto refresh = PrepareBranch(staged, particle, index, false);
      if (!refresh.ok()) return Failure(refresh, Stage::FiringBranch, key, BranchAt(index));
    }
    const auto refresh = CombineRates(staged, particle, particle.lastBranch);
    if (!refresh.ok()) return Failure(refresh, Stage::FiringBranch, key);
  }
  Mark mark = request;
  if (request == Mark::Drawn) {
    Transport::KeyedRandomStream random(staged.seed, particle.streamKey, OperatorId, particle.eventIndex);
    const auto restore = random.RestoreState(particle.random);
    if (!restore.ok()) return Failure(FromTransport(restore), Stage::Clock, key);
    mark = staged.control == Control::PrematureMark ? particle.prematureMark :
        DrawMark(particle.ratesPerS, random.UniformOpen01());
  }
  const std::size_t markIndex = static_cast<std::size_t>(mark);
  if (markIndex >= particle.ratesPerS.size() || !(particle.ratesPerS[markIndex] > 0) ||
      particle.eventIndex == std::numeric_limits<std::uint64_t>::max()) {
    return Failure(Status(JumpCode::Unresolved, "selected mark or next event key is unavailable"), Stage::Clock, key);
  }
  const std::size_t branchIndex = markIndex / 2;
  const auto branch = BranchAt(branchIndex);
  auto& firing = particle.branches[branchIndex];
  const auto transfer = markIndex % 2 ? firing.prepared.plus : firing.prepared.minus;
  if (firing.activity != BranchActivity::Active ||
      !(markIndex % 2 ? firing.prepared.rates.plusPerS : firing.prepared.rates.minusPerS)) {
    return Failure(Status(JumpCode::Unresolved, "selected mark has no current admissible transfer"),
                   Stage::FiringBranch, key, branch);
  }
  const std::size_t array = Polarization(branch, firing.helicity), bin = transfer.exchange.bin;
  const auto affected = staged.readers[array][bin];
  const auto oldBudget = staged.budgets[array][bin];
  const auto oldPitch = firing.wavePitch;
  const auto workPerPitch = firing.context.constraintJ;
  const auto oldParticle = particle.particle;
  const std::size_t otherIndex = 1 - branchIndex;
  const auto oldOtherOrbit = particle.branches[otherIndex].orbit;

  staged.budgets[array][bin] = transfer.sharedBudget;
  staged.spectrum.magneticEnergyJ[array][bin] = transfer.state.magneticEnergyJ;
  particle.particle = transfer.after;
  firing.wavePitch = transfer.state.wavePitch;
  if (IsDeclaredStop(particle.input.stops[branchIndex], firing.wavePitch)) firing.activity = BranchActivity::Stopped;
  ++particle.eventIndex;

  const auto firingStatus = PrepareBranch(staged, particle, branchIndex, false);
  if (!firingStatus.ok()) return Failure(firingStatus, Stage::FiringBranch, key, branch);
  const auto otherStatus = PrepareBranch(staged, particle, otherIndex, true);
  if (!otherStatus.ok()) return Failure(otherStatus, Stage::FiringBranch, key, BranchAt(otherIndex));
  if (particle.input.enabled[otherIndex] && !AuditOtherInvariant(oldOtherOrbit,
      particle.branches[otherIndex].orbit, firing.orbit.waveSpeedMPerS, oldParticle, particle.particle)) {
    return Failure(Status(JumpCode::Unresolved, "rebuilt other-branch invariant violates the Lorentz transfer identity"),
                   Stage::FiringBranch, key, BranchAt(otherIndex));
  }
  if (staged.control == Control::StaleOtherOrbit) {
    particle.staleRateOrbits[branchIndex] = firing.orbit;
    particle.staleRatePitches[branchIndex] = firing.wavePitch;
  }
  auto status = CombineRates(staged, particle, branchIndex);
  if (!status.ok()) return Failure(status, Stage::FiringBranch, key, branch);
  const bool absorbs = AllEnabledBranchesStopped(particle) ||
      (staged.control == Control::StopAbsorbsParticle && firing.activity == BranchActivity::Stopped);
  status = ArmNext(staged, particle, absorbs);
  if (!status.ok()) return Failure(status, Stage::Clock, key, branch);
  status = RecordLedger(staged, oldParticle, particle, branchIndex, transfer, oldBudget, oldPitch, workPerPitch);
  if (!status.ok()) return Failure(status, Stage::Ledger, key, branch);

  Outcome outcome;
  // Readers were indexed in stable-key order before the event. Only the
  // actual shared reservoir's waiting readers enter this transaction.
  for (const auto i : affected) {
    if (i == chosen) continue;
    auto& waiting = staged.particles[i];
    if (staged.control == Control::StaleSharedRates && staged.spectrum.magneticEnergyJ[array][bin] > 0) continue;
    status = PrepareBranch(staged, waiting, branchIndex, false);
    if (status.ok()) {
      // The inactive/paused rule still applies when K1 exhausts the sole
      // reservoir. No energy may be withdrawn from a zero-power bin.
      status = CombineRates(staged, waiting, waiting.lastBranch);
    }
    if (status.ok()) status = RerateClock(waiting, time);
    if (!status.ok()) {
      const auto failure = Failure(status, Stage::WaitingBranch, waiting.input.key, branch);
      if (staged.control == Control::NonTransactional) cell = std::move(staged);
      return failure;
    }
    outcome.reratedKeys.push_back(waiting.input.key);
  }
  particle.lastBranch = branchIndex;
  IndexReaders(staged);
  cell = std::move(staged);
  outcome.particleKey = key;
  outcome.branch = branch;
  outcome.mark = mark;
  outcome.timeS = time;
  outcome.transfer = transfer;
  outcome.jumped = true;
  return outcome;
}

bool ValidInput(const ParticleInput& input) {
  if (!Positive(input.weight) || !Positive(input.maximumPitchStep) || input.maximumPitchStep > 2 ||
      (!input.enabled[0] && !input.enabled[1]) ||
      (input.usePinnedStart && (!KnownBranch(input.pinnedBranch) || !input.enabled[Index(input.pinnedBranch)] ||
          !std::isfinite(input.pinnedWavePitch) || std::fabs(input.pinnedWavePitch) > 1))) return false;
  for (const auto& stops : input.stops) {
    if (!(stops.lowerWavePitch >= -1 && stops.upperWavePitch <= 1 &&
          stops.lowerWavePitch < stops.upperWavePitch) || stops.control != InterfaceControl::None) return false;
  }
  return true;
}

bool SameBits(double a, double b) { return std::memcmp(&a,&b,sizeof(a)) == 0; }

// The epoch, identity, generation and validity describe the realization at
// a cut. All physical coefficients and the contract that admits them must
// remain identical for the exact no-op. Compare named values; strings and
// vectors have process-local representations and structs may have padding.
bool SamePhysics(const RC::Spectrum& a, const RC::Spectrum& b) {
  const auto& x = a.domain;
  const auto& y = b.domain;
  return a.polarizationResolved == b.polarizationResolved &&
      SameBits(a.volumeM3,b.volumeM3) && SameBits(a.meanMagneticFieldT,b.meanMagneticFieldT) &&
      SameBits(a.alfvenSpeedMPerS,b.alfvenSpeedMPerS) &&
      SameBits(a.vacuumPermeabilityHPerM,b.vacuumPermeabilityHPerM) &&
      x.authority == y.authority && x.provenance == y.provenance &&
      x.plasmaCompositionIdentity == y.plasmaCompositionIdentity && x.thermalStateIdentity == y.thermalStateIdentity &&
      SameBits(x.maximumDeltaBOverB,y.maximumDeltaBOverB) &&
      SameBits(x.maximumKThermalIonGyroradius,y.maximumKThermalIonGyroradius) &&
      SameBits(x.thermalIonGyroradiusM,y.thermalIonGyroradiusM) &&
      SameBits(x.maximumAlfvenSpeedOverC,y.maximumAlfvenSpeedOverC) &&
      SameBits(x.ionInertialLengthM,y.ionInertialLengthM) &&
      SameBits(x.maximumKIonInertialLength,y.maximumKIonInertialLength) &&
      SameBits(x.ionCyclotronFrequencyRadPerS,y.ionCyclotronFrequencyRadPerS) &&
      SameBits(x.maximumWaveFrequencyOverIonCyclotron,y.maximumWaveFrequencyOverIonCyclotron);
}

bool ValidClockAtCut(const Clock& clock, long double now) {
  if (!Nonnegative(clock.anchorTimeS) || clock.anchorTimeS > now ||
      !Nonnegative(clock.anchorOpticalDepth) || !Nonnegative(clock.ratePerS)) return false;
  if (!clock.armed)
    return !clock.paused && !clock.due && clock.anchorOpticalDepth == 0 &&
        clock.ratePerS == 0 && clock.deadlineS == NoDeadline;
  if (clock.paused != (clock.ratePerS == 0) || clock.due != (clock.anchorOpticalDepth == 0)) return false;
  // A due-paused depth may have become zero at an *earlier* cut. Only a
  // positive-rate clock can fire; its deadline must be at or after now.
  if (clock.paused && !clock.due) return clock.deadlineS == NoDeadline;
  return std::isfinite(clock.deadlineS) && clock.deadlineS >= clock.anchorTimeS &&
      (clock.paused || clock.deadlineS >= now);
}

} // namespace

long double ResidualDepth(const Clock& clock, long double timeS) {
  return clock.due ? 0 : std::fma(-clock.ratePerS, timeS - clock.anchorTimeS, clock.anchorOpticalDepth);
}

bool MarksRepresentable(const std::array<long double, 4>& rates) {
  if (!std::all_of(rates.begin(), rates.end(), Nonnegative)) return false;
  const long double total = Total(rates);
  if (total == 0) return true;
  if (!Positive(total)) return false;
  constexpr long double Grid = 9007199254740992.0L; // Exactly 2^53.
  const auto boundary = Cumulative(rates, total);
  for (std::size_t i = 0; i < rates.size(); ++i) {
    if (rates[i] == 0) continue;
    // The smallest grid integer in [C_i,C_{i+1}) is ceil(2^53 C_i)
    // with a lower limit of 1; 2^53 itself never occurs on this stream.
    const long double k = std::max(1.0L, std::ceil(Grid * boundary[i]));
    if (!(k < Grid && k < Grid * boundary[i + 1])) return false;
  }
  return true;
}

Outcome Initialize(const Config& config, const std::vector<ParticleInput>& inputs, Cell* cell) {
  if (!cell || inputs.empty() || config.spectrum.domain.authority != RC::DomainAuthority::ValidationStudy ||
      !KnownControl(config.control) || !Nonnegative(config.spectrum.epochS)) {
    return Failure(Status(JumpCode::InvalidInput, "A4 requires a populated, private validation cell"), Stage::Input);
  }
  const auto domain = RC::ValidateSpectrum(config.spectrum);
  if (!domain.ok()) return Failure(FromTransport(domain), Stage::Input);
  Cell candidate;
  candidate.seed = config.seed;
  candidate.control = config.control;
  candidate.nowS = config.spectrum.epochS;
  candidate.spectrum = config.spectrum;
  candidate.budgets = config.budgets;
  const bool useDouble = std::all_of(config.budgets.begin(), config.budgets.end(),
      [](const std::vector<Budget>& array) { return array.empty(); });
  for (std::size_t a = 0; a < candidate.budgets.size(); ++a) {
    auto& budgets = candidate.budgets[a];
    const auto& values = candidate.spectrum.magneticEnergyJ[a];
    if (useDouble) {
      for (const double value : values) budgets.push_back(Budget(value));
    }
    if (budgets.size() != values.size()) {
      return Failure(Status(JumpCode::InvalidInput, "shared budget dimensions differ from the spectrum"), Stage::Input);
    }
    for (std::size_t bin = 0; bin < budgets.size(); ++bin) {
      double value = 0;
      const auto projection = ProjectSharedBudget(budgets[bin], &value);
      if (!projection.ok()) return Failure(projection, Stage::Input);
      if (value != values[bin]) {
        return Failure(Status(JumpCode::InvalidInput, "initial binary64 spectrum differs from the exact budget"), Stage::Input);
      }
    }
  }
  candidate.particles.reserve(inputs.size());
  for (std::size_t ordinal = 0; ordinal < inputs.size(); ++ordinal) {
    const auto& input = inputs[ordinal];
    if (!ValidInput(input)) {
      return Failure(Status(JumpCode::InvalidInput, "invalid validation particle pitch or weight"), Stage::Input, input.key);
    }
    ParticleState particle;
    particle.input = input;
    particle.particle = input.particle;
    particle.streamKey = config.control == Control::OrderDependentRandom ? ordinal : input.key;
    particle.lastBranch = input.enabled[0] ? 0 : 1;
    if (input.usePinnedStart) {
      const auto orbit = RC::PrepareOrbit(candidate.spectrum, input.pinnedBranch, input.particle);
      if (!orbit.status.ok()) return Failure(FromTransport(orbit.status), Stage::Input, input.key, input.pinnedBranch);
      const auto point = RC::ToPlasmaFrame(orbit.orbit, input.pinnedWavePitch);
      if (!point.status.ok()) return Failure(FromTransport(point.status), Stage::Input, input.key, input.pinnedBranch);
      auto& pinned = particle.branches[Index(input.pinnedBranch)];
      pinned.orbit = orbit.orbit;
      pinned.wavePitch = input.pinnedWavePitch;
      particle.particle = point.particle;
    }
    candidate.particles.push_back(std::move(particle));
  }
  std::sort(candidate.particles.begin(), candidate.particles.end(),
      [](const ParticleState& a, const ParticleState& b) { return a.input.key < b.input.key; });
  for (std::size_t i = 0; i < candidate.particles.size(); ++i) {
    auto& particle = candidate.particles[i];
    const auto key = particle.input.key;
    if (i > 0 && candidate.particles[i - 1].input.key == key) {
      return Failure(Status(JumpCode::InvalidInput, "particle keys must be unique in a cell"), Stage::Input, key);
    }
    for (std::size_t branch = 0; branch < 2; ++branch) {
      const bool pinned = particle.input.usePinnedStart && Index(particle.input.pinnedBranch) == branch;
      const auto status = PrepareBranch(candidate, particle, branch, !pinned);
      if (!status.ok()) return Failure(status, Stage::InitialBranch, key, BranchAt(branch));
      if (config.control == Control::StaleOtherOrbit) {
        particle.staleRateOrbits[branch] = particle.branches[branch].orbit;
        particle.staleRatePitches[branch] = particle.branches[branch].wavePitch;
      }
    }
    auto status = CombineRates(candidate, particle, particle.lastBranch);
    if (status.ok()) status = ArmNext(candidate, particle, false);
    if (!status.ok()) return Failure(status, Stage::Clock, key);
  }
  IndexReaders(candidate);
  candidate.initialized = true;
  *cell = std::move(candidate);
  return Outcome();
}

namespace {
Outcome AdvanceToCut(Cell* cell, long double cutoffS, bool halfOpen) {
  if (!cell || !cell->initialized || !(cell->nowS <= cutoffS) ||
      cell->departuresSinceRebase != 0 ||
      (cell->hasValidityInterval &&
       (cell->validFromS == cell->validUntilS || cutoffS > cell->validUntilS))) {
    return Failure(Status(JumpCode::InvalidInput, "invalid A4 time cut or cell state"), Stage::Input);
  }
  std::size_t selected = NoIndex;
  long double deadline = NoDeadline;
  for (std::size_t i = 0; i < cell->particles.size(); ++i) {
    if (cell->particles[i].arrivalNeedsPreparation)
      return Failure(Status(JumpCode::InvalidInput, "arrival requires destination rebase"),
                     Stage::Input, cell->particles[i].input.key);
    const auto& clock = cell->particles[i].clock;
    if (halfOpen && !ValidClockAtCut(clock,cell->nowS)) {
      return Failure(Status(JumpCode::InvalidInput, "invalid clock before a half-open advance"),
                     Stage::Clock, cell->particles[i].input.key);
    }
    if (clock.armed && clock.ratePerS > 0 &&
        (!std::isfinite(clock.deadlineS) || clock.deadlineS < cell->nowS)) {
      return Failure(Status(JumpCode::InvalidInput, "active clock deadline is stale or non-finite"),
                     Stage::Clock, cell->particles[i].input.key);
    }
    if (clock.armed && clock.ratePerS > 0 && clock.deadlineS < deadline) {
      selected = i;
      deadline = clock.deadlineS;
    }
  }
  if (selected != NoIndex && (deadline < cutoffS || (!halfOpen && deadline == cutoffS)))
    return Fire(*cell, selected, deadline, Mark::Drawn);
  if (halfOpen && selected != NoIndex && deadline == cutoffS) {
    // All equal-deadline keys are due in the next interval, even if a
    // fused reevaluation of tau-Q*dt would leave a tiny positive residual.
    // The validated earliest deadline and every equal active rate are
    // finite; setting depth to zero cannot fail or consume randomness.
    for (auto& particle : cell->particles) {
      auto& clock = particle.clock;
      if (clock.armed && clock.ratePerS > 0 && clock.deadlineS == cutoffS)
        SetDeadline(clock, cutoffS, 0, clock.ratePerS);
    }
  }
  // A +infinity request means 'take one event', not advancing an eventless
  // cell to an unusable epoch. Finite cuts only change the cell's time.
  if (std::isfinite(cutoffS)) cell->nowS = cutoffS;
  Outcome outcome;
  outcome.timeS = cell->nowS;
  return outcome;
}
} // namespace

Outcome Advance(Cell* cell, long double cutoffS) { return AdvanceToCut(cell, cutoffS, false); }
Outcome AdvanceBefore(Cell* cell, long double cutoffS) { return AdvanceToCut(cell, cutoffS, true); }

Outcome Rebase(Cell* cell, const RC::Spectrum& background, long double validFromS,
               long double validUntilS, const std::vector<ParticleUpdate>& mapped,
               long double cutTimeS, RebaseReceipt* receipt) {
  if (!cell || !cell->initialized || !receipt || !std::isfinite(validFromS) ||
      !std::isfinite(validUntilS) || cutTimeS != cell->nowS || !(validFromS <= cutTimeS) ||
      !(cutTimeS < validUntilS || (cutTimeS == validFromS && cutTimeS == validUntilS)))
    return Failure(Status(JumpCode::InvalidInput, "invalid rebase cut, validity or output"), Stage::Input);
  const auto domain = RC::ValidateDomain(background);
  if (!domain.ok()) return Failure(FromTransport(domain), Stage::Input);
  if (background.domain.authority != RC::DomainAuthority::ValidationStudy ||
      background.kEdgesPerM != cell->spectrum.kEdgesPerM)
    return Failure(Status(JumpCode::InvalidInput, "rebase requires the same grid and study authority"), Stage::Input);
  // Canonical key order makes both branch preparation and the reported
  // failure independent of the caller's iteration order. Keep the stored
  // mass and charge; the material map supplies only the two SI momenta.
  auto ordered = mapped;
  std::sort(ordered.begin(), ordered.end(), [](const ParticleUpdate& a, const ParticleUpdate& b) {
    return a.key < b.key;
  });
  bool full = cell->departuresSinceRebase != 0 || !SamePhysics(background,cell->spectrum);
  for (std::size_t i=0; i<cell->particles.size(); ++i) {
    const auto& p = cell->particles[i];
    if (i == ordered.size() || ordered[i].key > p.input.key)
      return Failure(Status(JumpCode::InvalidInput, "missing material particle update"), Stage::Input, p.input.key);
    const auto& update = ordered[i];
    if (update.key < p.input.key)
      return Failure(Status(JumpCode::InvalidInput, "duplicate or unknown material particle key"), Stage::Input, update.key);
    if (!std::isfinite(update.parallelMomentumKgMPerS) || !Nonnegative(update.perpendicularMomentumKgMPerS))
      return Failure(Status(JumpCode::InvalidInput, "invalid mapped plasma momentum"), Stage::Input, update.key);
    if (!ValidClockAtCut(p.clock,cutTimeS))
      return Failure(Status(JumpCode::InvalidInput, "invalid clock at the material cut"), Stage::Clock, p.input.key);
    full = full || p.arrivalNeedsPreparation ||
        !SameBits(update.parallelMomentumKgMPerS,p.particle.parallelMomentumKgMPerS) ||
        !SameBits(update.perpendicularMomentumKgMPerS,p.particle.perpendicularMomentumKgMPerS);
  }
  if (ordered.size() > cell->particles.size())
    return Failure(Status(JumpCode::InvalidInput, "extra material particle update"), Stage::Input, ordered[cell->particles.size()].key);
  RebaseReceipt closed;
  closed.closedSubstep = cell->ledger;
  for (std::size_t a=0; a<cell->budgets.size(); ++a) {
    const auto& old = cell->budgets[a];
    if (old.size() != background.magneticEnergyJ[a].size() || old.size() != cell->spectrum.magneticEnergyJ[a].size())
      return Failure(Status(JumpCode::InvalidInput, "rebase changed bin dimensions"), Stage::Input);
    for (std::size_t k=0; k<old.size(); ++k) {
      double projected = 0;
      long double discard = 0;
      const auto status = ProjectSharedBudget(old[k], &projected, &discard);
      if (!status.ok()) return Failure(status, Stage::Ledger);
      full = full || !SameBits(background.magneticEnergyJ[a][k], projected) ||
          !SameBits(background.magneticEnergyJ[a][k], cell->spectrum.magneticEnergyJ[a][k]);
      closed.discarded[a].push_back({discard, old[k].errorJ});
    }
  }
  if (full) {
    // Every rate and target reads this one candidate background. A failed
    // rebuild must publish neither a new clock nor an external discard.
    Cell candidate = *cell;
    candidate.spectrum = background;
    for (std::size_t a=0; a<candidate.budgets.size(); ++a)
      for (std::size_t k=0; k<candidate.budgets[a].size(); ++k)
        candidate.budgets[a][k] = Budget(background.magneticEnergyJ[a][k]);
    for (std::size_t i=0; i<ordered.size(); ++i) {
      auto& p = candidate.particles[i];
      p.particle.parallelMomentumKgMPerS = ordered[i].parallelMomentumKgMPerS;
      p.particle.perpendicularMomentumKgMPerS = ordered[i].perpendicularMomentumKgMPerS;
      for (std::size_t b=0; b<p.branches.size(); ++b) {
        const auto status = PrepareBranch(candidate,p,b,true);
        if (!status.ok()) return Failure(status,Stage::RebaseBranch,p.input.key,BranchAt(b));
      }
      // tau_new = tau_anchor - Q_old*(t_cut-t_anchor). The existing
      // clock maps zero residual to due, zero rate to paused, preserves a
      // future equal-rate deadline, and never draws a fresh exponential.
      auto status = CombineRates(candidate,p,p.lastBranch);
      if (status.ok()) status = RerateClock(p,cutTimeS);
      if (!status.ok()) return Failure(status,Stage::Clock,p.input.key);
      p.arrivalNeedsPreparation = false;
    }
    candidate.departuresSinceRebase = 0;
    IndexReaders(candidate);
    closed.reseeded = true;
    *cell = std::move(candidate);
  } else {
    // Exact no-op keeps the pinned firing orbit, all stream and clock
    // bits, and both budget limbs. Projection was only a read here.
    for (auto& a : closed.discarded) a.clear();
    cell->spectrum.identity = background.identity;
    cell->spectrum.generation = background.generation;
    cell->spectrum.epochS = background.epochS;
  }
  cell->hasValidityInterval = true;
  cell->validFromS = validFromS;
  cell->validUntilS = validUntilS;
  cell->ledger = Ledger();
  *receipt = std::move(closed);
  Outcome outcome;
  outcome.timeS = cutTimeS;
  return outcome;
}

Outcome Force(Cell* cell, std::uint64_t particleKey, Mark mark) {
  if (!cell || !cell->initialized || cell->spectrum.domain.authority != RC::DomainAuthority::ValidationStudy ||
      (cell->hasValidityInterval && cell->nowS >= cell->validUntilS) || cell->departuresSinceRebase != 0 ||
      std::any_of(cell->particles.begin(),cell->particles.end(),
                  [](const ParticleState& p){return p.arrivalNeedsPreparation;})) {
    return Failure(Status(JumpCode::InvalidInput, "forced replay requires an initialized validation cell"), Stage::Input);
  }
  const auto index = FindParticle(*cell, particleKey);
  if (index == NoIndex || !cell->particles[index].clock.armed || !(cell->particles[index].clock.ratePerS > 0)) {
    return Failure(Status(JumpCode::InvalidInput, "forced replay particle has no live clock"), Stage::Clock, particleKey);
  }
  return Fire(*cell, index, cell->nowS, mark);
}

bool SetFixtureClock(Cell* cell, std::uint64_t key, const Clock& clock) {
  if (!cell || !cell->initialized || cell->spectrum.domain.authority != RC::DomainAuthority::ValidationStudy ||
      !(clock.anchorTimeS <= cell->nowS) || !Nonnegative(clock.anchorTimeS) ||
      !Nonnegative(clock.anchorOpticalDepth) || !Nonnegative(clock.ratePerS) ||
      !(clock.deadlineS >= clock.anchorTimeS) ||
      (clock.armed && clock.paused != (clock.ratePerS == 0)) ||
      (clock.armed && !clock.paused && (!std::isfinite(clock.deadlineS) || clock.deadlineS < cell->nowS)) ||
      (clock.due && (!clock.armed || clock.anchorOpticalDepth != 0 || !std::isfinite(clock.deadlineS))) ||
      (clock.armed && !clock.due && clock.anchorOpticalDepth == 0) ||
      (clock.armed && clock.paused && !clock.due && clock.deadlineS != NoDeadline) ||
      (!clock.armed && (clock.anchorOpticalDepth != 0 || clock.ratePerS != 0 || clock.paused))) return false;
  const auto index = FindParticle(*cell, key);
  if (index == NoIndex) return false;
  cell->particles[index].clock = clock;
  return true;
}

} // namespace A4
} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP
