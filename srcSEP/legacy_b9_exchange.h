#ifndef SRCSEP_LEGACY_B9_EXCHANGE_H
#define SRCSEP_LEGACY_B9_EXCHANGE_H

#include "transport_common.h"
#include "util/sep_b9_legacy_exchange.h"

namespace SEP { namespace Turbulence { namespace PICAdapter {

enum class B9Mode { PrescribedTransfer, Coupled, FrozenWaves, ExchangeOff };

// B9 holds authoritative pitch metadata in a bounded native cohort. The
// initial loader gives each particle its own stable physical identity.
// The first admitted decks keep particles on their original owner.
struct B9Particle {
  std::uint64_t id = 0;
  int segment = -1;
  int bin = -1;                         // prescribed resolved owner
  long double requestTotalJ = 0.0L;     // prescribed total wave energy [J]
  LegacyExchange::PitchMesh mesh;
  std::size_t pitchState = 0;
  long double opticalDepth = 0;
  // The opted-in restart workflow consumes this prescribed request with
  // its energy payment. A zero request ID retains the B9 witness behavior.
  std::uint64_t requestId = 0;
  std::uint64_t requestInterval = 0;
  bool requestConsumed = false;
};

struct B9Receipt {
  std::uint64_t particles = 0, events = 0;
  long double particleJ = 0.0L, magneticJ = 0.0L;
  long double externalHoldingJ = 0.0L; // total J supplied to the scored domain
  long double toleranceJ = 0.0L;
  long double firstParticleRatePerS = 0; // readback from the actual frozen table
};

// A validation observer reads the last committed interval's local links.
// These are derived observations. Resuming regenerates them for the new step.
struct B9ObservedEvent {
  std::uint64_t particleId;
  LegacyExchange::ScatterEvent link;
};

struct B9Diagnostic {
  LegacyExchange::Frame frame;
  B9Mode mode = B9Mode::PrescribedTransfer;
  std::vector<B9Particle> particles;
  B9Receipt last;
  std::uint64_t completed = 0;
  bool restartEnabled = false;
  // B11's short independent bin audit uses the same read-only event
  // receipts without opting in to restart or changing the transaction.
  bool observeEvents = false;
  bool observeWorkerAssignments = false;
  bool batchCommitted = true;
  std::vector<B9ObservedEvent> observedEvents;
  std::vector<int> observedWorkers;
  std::vector<std::pair<std::uint64_t,int>> observedWorkerAssignments;
};

Transport::Status SelectB9Diagnostic(B9Diagnostic*);
bool B9DiagnosticActive();
// Read-only while workers are joined. The checkpoint publishes a fully
// prepared replacement only after its all-rank readiness vote.
const B9Diagnostic* B9CheckpointOwner();
bool B9CheckpointQueuesEmpty();
bool B9CheckpointQuiescent();
void CommitB9Checkpoint(B9Diagnostic& prepared) noexcept;
// Called by native FTE after Load/Prepare, before the conventional pitch kick.
void StageB9Particle(const Transport::PICAdapter::ParticleContext& before, double durationS);
// Quiescent wave driver, after PIC worker join. On refusal native particle
// phase, random history and all wave arrays retain their entry values.
Transport::Status AdvanceB9(double durationS, double* appliedMagneticJ = nullptr);

} } }
#endif
