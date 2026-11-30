#ifndef SRCSEP_FINITE_WAVE_A4_ENGINE_H
#define SRCSEP_FINITE_WAVE_A4_ENGINE_H

#include "sep_finite_wave_jump.h"

#include <array>
#include <cstdint>
#include <limits>
#include <vector>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {
namespace A4 {

namespace RC = Transport::ResonantCollision;

// The combined generator's four outcomes follow A4 decision D6. Drawn is
// only a request to sample the current mark, never a stored event outcome.
enum class Mark { PlusMinus, PlusPlus, MinusMinus, MinusPlus, Drawn };
enum class Control {
  None, StaleSharedRates, PrematureMark, SingleBranchClock, StaleOtherOrbit,
  OrderDependentRandom, NonTransactional, StopAbsorbsParticle
};
enum class BranchActivity { Inactive, Active, Stopped, Disabled };
enum class Stage { Input, InitialBranch, FiringBranch, WaitingBranch, Clock, Ledger };

using Budget = SharedBinBudget;
using Budgets = std::array<std::vector<Budget>, 4>;

// Cell-local validation state. The input spectrum is a frozen SI background;
// its four arrays are updated only on this private copy by accepted events.
struct Config {
  RC::Spectrum spectrum;
  Budgets budgets; // All empty selects the binary64 input spectrum as exact.
  std::uint64_t seed = 0;
  Control control = Control::None;
};

struct ParticleInput {
  std::uint64_t key = 0;
  RC::Particle particle;
  double weight = 0; // Number of represented physical particles.
  double maximumPitchStep = 0;
  unsigned maximumHalvings = 0;
  std::array<bool, 2> enabled{{true, true}};
  // Validation-only stop flags/pitches indexed by propagation branch. The
  // engine derives a resonant helicity and supplies the mesh and weight.
  std::array<MultiBinOptions, 2> stops;
  // A deterministic fixture can choose a point on the orbit of particle
  // (e.g. exactly 1/2 on G1). The other orbit is Lorentz-transformed from
  // the plasma-frame momenta at that point, as in a normal initialization.
  bool usePinnedStart = false;
  RC::Branch pinnedBranch = RC::Branch::AlongB;
  double pinnedWavePitch = 0;
};

struct Clock {
  long double anchorTimeS = 0;
  long double anchorOpticalDepth = 0;
  long double ratePerS = 0;
  long double deadlineS = std::numeric_limits<long double>::infinity();
  bool armed = false;
  bool paused = false;
  bool due = false;
};

struct BranchState {
  BranchActivity activity = BranchActivity::Disabled;
  RC::Orbit orbit;
  RC::Helicity helicity = RC::Helicity::Right;
  double wavePitch = 0;
  MultiBinContext context;
  MultiBinState state;
  PreparedMultiBinStep prepared;
  std::vector<std::size_t> readBins;
};

struct ParticleState {
  ParticleInput input;
  RC::Particle particle;
  std::array<BranchState, 2> branches;
  std::array<long double, 4> ratesPerS{{0, 0, 0, 0}};
  long double totalRatePerS = 0;
  Clock clock;
  Transport::KeyedRandomStreamState random;
  std::uint64_t eventIndex = 0;
  std::uint64_t streamKey = 0;
  std::size_t lastBranch = 0;
  // Counts actual branch preparations, including inactive readers. Staging
  // keeps them transactional, so a rejected event consumes no count.
  std::array<std::uint64_t,2> branchPreparations{{0,0}};
  Mark prematureMark = Mark::Drawn;
  // K4 alone retains the phase on which each branch last fired. The normal
  // engine never reads these intentionally stale rate witnesses.
  std::array<RC::Orbit, 2> staleRateOrbits;
  std::array<double, 2> staleRatePitches{{0, 0}};
};

struct Ledger {
  long double particleEnergyChangeJ = 0;
  long double particleParallelMomentumChangeKgMPerS = 0;
  std::array<long double, 2> magneticChangeJ{{0, 0}};
  std::array<long double, 2> projectedMagneticChangeJ{{0, 0}}; // RC binary64 view.
  long double totalEnergyResidualJ = 0;
  long double canonicalPseudomomentumResidualKgMPerS = 0;
  long double energyBoundJ = 0;
  long double pseudomomentumBoundKgMPerS = 0;
  std::array<long double, 2> branchResidualJ{{0, 0}};
  std::array<long double, 2> branchBoundJ{{0, 0}};
  // Background impulse along the fixed local B, audited separately [kg m/s].
  long double backgroundParallelReceiptKgMPerS = 0;
};

struct Cell {
  RC::Spectrum spectrum;
  Budgets budgets;
  std::vector<ParticleState> particles; // Ascending stable particle key.
  // Array and k-bin indexes match the spectrum. Entries index particles.
  std::array<std::vector<std::vector<std::size_t>>, 4> readers;
  long double nowS = 0;
  std::uint64_t seed = 0;
  Control control = Control::None;
  Ledger ledger;
  bool initialized = false;
};

struct Outcome {
  JumpStatus status;
  Stage stage = Stage::Input;
  std::uint64_t particleKey = 0; // Failure source, or the firing key on success.
  RC::Branch branch = RC::Branch::AlongB;
  Mark mark = Mark::Drawn;
  long double timeS = 0;
  bool jumped = false;
  OneBinTarget transfer;
  std::vector<std::uint64_t> reratedKeys;
};

// Absolute times are measured in the plasma frame. Each operation publishes
// only an accepted private transaction and returns at most one event.
Outcome Initialize(const Config& config, const std::vector<ParticleInput>& inputs,
                   Cell* cell);
Outcome Advance(Cell* cell, long double cutoffS);
Outcome Force(Cell* cell, std::uint64_t particleKey, Mark mark);

// A4 has a distinct stream key. Exposing it allows a deterministic fixture
// to find marks, using the ordinary RNG grid rather than injecting draws.
constexpr std::uint64_t OperatorId = UINT64_C(0x4657454134);
long double ResidualDepth(const Clock& clock, long double timeS);
bool MarksRepresentable(const std::array<long double, 4>& ratesPerS);

// Explicit ValidationStudy diagnostic for FWE21. No engine randomness is
// consumed, and positive-rate and due-paused states are checked on restore.
bool SetFixtureClock(Cell* cell, std::uint64_t key, const Clock& clock);

} // namespace A4
} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP

#endif
