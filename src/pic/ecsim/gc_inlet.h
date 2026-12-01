#ifndef AMPS_ECSIM_GC_INLET_H
#define AMPS_ECSIM_GC_INLET_H

#include "../pic.h"
#include <array>
#include <cstdint>

#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
#include "../gyro/gc_inlet_sampler.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM::Inlet {

void InitParticleExtensions();
void MarkTimeAdvanceStarted();
void CheckLegacyCreation(int species);
bool CanCheckpoint();
#if _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
void CheckCheckpointParticle(const ParticleBuffer::byte* particle);
void CheckDepositParticle(const ParticleBuffer::byte* particle);
#endif
std::uint64_t ParticleLayoutTag();

#if _PIC_GC_MARKER_ID_MODE_ == _PIC_MODE_ON_
enum class Origin : std::uint64_t { Initial=1, Inlet=2 };

// All counts are exclusive limits. Keys include species/source when
// their ordinals are local to one source. Configure consistently on all
// ranks before creating markers or reading their checkpoint.
void SetIdentifierRanges(std::uint64_t locations,std::uint64_t steps,std::uint64_t ordinals);
std::uint64_t MakeIdentifier(Origin origin,std::uint64_t location,std::uint64_t step,std::uint64_t ordinal);
void SetIdentifier(ParticleBuffer::byte* particle,std::uint64_t identifier);
std::uint64_t Identifier(const ParticleBuffer::byte* particle);
#endif

#if _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
using Block=cTreeNodeAMR<Mesh::cDataBlockAMR>;
using Face=GYROKINETIC::Inlet::Face;

// The application chooses a reservoir with the prescribed matching
// time levels, or the bounded homogeneous FD/B0 coupled fixture.
enum class Scope { StaticMatchingFields, HomogeneousFdB0 };
using BeforeDeposit=void (*)();
// Configure after initializing the prescribed levels and physical boundary
// types. An owner-only rank may use a null callback. Static matching fields
// are checked against the initial owned field data on a fixed topology.
// The homogeneous FD/B0 fixture supplies its nonzero boundary B vector in
// code units. The inlet and owner stages use the declared scope on every rank.
void Configure(Scope scope,BeforeDeposit callback,const double* homogeneousB0=nullptr);
void RunBeforeParticleExchange();
void ResolveAfterParticleExchange();

enum class Outcome { Crossing, SenderDiagnostic, Accepted, Excluded, DomainExit, BodyContact, Count };

struct Key {
  std::uint64_t element, step, ordinal;
};

struct Crossing {
  Key key;
  double face[3], outward[3];
  int species;
  double vParallel, mu, age, representedWeight;
};

struct Event {
  Key key;
  Outcome outcome;
  int species;
  double representedWeight;
  double energy;
  double x[3];
  GYROKINETIC::Inlet::Result response;
};

// Observers run serially. The owner issues final verdicts and the
// injector issues crossings. Match them by the original event key.
using Observer=void (*)(const Event&);
extern Observer Observe;

struct Tally {std::uint64_t count=0; double representedWeight=0;};
// Rank-local records. Aggregate counts and weights by original step and
// face element from the observer when reporting global inlet statistics.
const std::array<Tally,static_cast<unsigned>(Outcome::Count)>& StepTallies();

// Sample at a locally owned inlet element using the common rate and
// crossing law in gyro/gc_inlet_sampler.h. Submit each sampled or
// prescribed event exactly once from the configured callback.
Face GatherFace(double x[3],const double outward[3],Block* block);
void Submit(const Crossing& event,Block* faceBlock);
#endif

}
#endif
#endif
