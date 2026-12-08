#ifndef SRCSEP_TEST_SEP_A5_CHRONOLOGY_H
#define SRCSEP_TEST_SEP_A5_CHRONOLOGY_H
#include "sep_a5_chronology_geometry.h"
#include "../util/sep_finite_wave_a5_migration.h"
#include <map>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5 {
// Faults in the controlled G4 experiment. Each keeps the accepted
// transfer kernel; the altered stage ordering or coefficients are explicit.
enum class G4Control { Nominal,K8,K10,K14,K15,DoubleCompression };
struct ChronologyDeck {
  G4Control g4Control=G4Control::Nominal;
  TubeDeck tube;
  bool exactPerpendicularParticleMap=false; // Closed-form G4 comparator only.
  bool movePositions=false; // Static two-cell X1 alone transports particle labels.
  bool traceEvents=false;
  // Upper bound on libm error in ulps, for THIS deck's actual escaped
  // pieces. Zero means no enclosure supplied: nonzero X escape then refuses.
  double escapeLibmUlps=0;
};
struct OuterLedger {
  long double particleChangeJ=0,totalWaveChangeJ=0,externalJ=0,compressionJ=0;
  long double materialReceiptJ=0,discardJ=0,migrationJ=0;
  long double pressureWorkOutJ=0,collisionBoundJ=0,wkbBoundMagneticJ=0;
  long double residualJ=0,boundJ=0,absoluteOperandsJ=0;
  std::size_t operandCount=0;
};
struct MaterialReceipt {
  std::array<WKB::ComponentLedger,4> wave;
  std::vector<std::shared_ptr<const MT::GeometryCandidate>> geometry;
  WKB::BoundaryFlux lowerFlux,upperFlux; // Per-bin outward magnetic, action and pressure-work at each cap.
  std::vector<WKB::FourBins> signedFaceMagneticJ; // Positive along increasing label.
  std::vector<A4::RebaseReceipt> rebase;
  std::vector<MigrationReceipt> migration;
  std::vector<long double> materialReceiptJ;
  std::array<long double,4> componentBoundsMagneticJ{{}};
  std::string beforeIdentity,afterIdentity;
};
// Optional initial state for L1-S and other prescribed images. Every
// supplied two-limb budget must project onto the corresponding snapshot
// component. A start at positive time requires the exact external account
// from the same history, including its original revision-1 binding.
struct InitialChronologyImage {
  std::vector<A4::Budgets> budgets;
  WKB::ExternalSpectralAccount account;
};
struct ChronologyState {
  ChronologyDeck deck;
  std::shared_ptr<const PW::Snapshot> origin,snapshot;
  WKB::InitialReservoir lower,upper;
  WKB::ExternalSpectralAccount account;
  std::vector<A4::Cell> engines;
  std::map<std::uint64_t,double> positionM;
  std::uint64_t step=0;
  std::vector<OuterLedger> lastLedger; // One entry per cell.
};
struct ReaderTrace {
  std::uint64_t key;
  std::array<long double,4> ratesPerS;
  long double totalRatePerS;
};
struct EventTrace {
  std::size_t cell,component,bin;
  std::uint64_t key,eventIndex;
  A4::Mark mark;
  long double timeS;
  WKB::FourBins magneticJ;
  std::vector<ReaderTrace> rerated;
  ReaderTrace firing;
  A4::Clock rearmed;
};
enum class OuterPhase { Empty,Collision,CollisionComplete,Committed,Rejected };
struct OuterTransaction {
  ChronologyState before,candidate;
  MaterialReceipt first,second;
  std::vector<EventTrace> trace;
  std::map<std::uint64_t,long double> endDepth;
  OuterPhase phase=OuterPhase::Empty;
  double middleS=0,endS=0;
  std::string collisionSnapshotIdentity;
};
// Both start and continue preserve the publicly committed state. Copying
// an open transaction saves its exact streams, due states, observers,
// staged bins, external-account limbs and rollback point for private replay.
A4::Outcome InitializeChronology(const ChronologyDeck& deck,const std::shared_ptr<const PW::Snapshot>& origin,
    const std::shared_ptr<const PW::Snapshot>& start,std::uint64_t seed,
    const std::vector<std::vector<A4::ParticleInput>>& inputs,const std::map<std::uint64_t,double>& positions,
    ChronologyState* state,const InitialChronologyImage* saved=nullptr);
A4::Outcome StartOuter(const ChronologyState& state,double dtS,OuterTransaction* transaction);
A4::Outcome AdvanceCollision(OuterTransaction* transaction);
// Diagnostic forced mark at the current collision clock. The shared observer
// records exactly the same post-event fields as a naturally selected mark.
A4::Outcome ForceCollision(OuterTransaction* transaction,std::size_t cell,std::uint64_t key,A4::Mark mark);
// Optional readback at the C -> M interface. Evidence must sample S_b before
// the final material stage can add genuine spectral escape to the account.
struct CollisionProjectionAudit {
  PW::EvolutionOperationLedger operation;
  WKB::ExternalSpectralAccount account;
};
A4::Outcome FinishOuter(OuterTransaction* transaction,ChronologyState* state,
    CollisionProjectionAudit* projection=nullptr);
// Controlled refusal probe for FWE31. It sees only the unpublished final
// material cut, immediately before A4 validates its mapped momenta and
// private RC view. The normal driver supplies no modifier.
using RebaseInputProbe = void (*)(A4::RC::Spectrum&,std::vector<A4::ParticleUpdate>&);
A4::Outcome FinishOuterWithRebaseProbe(OuterTransaction* transaction,ChronologyState* state,
    CollisionProjectionAudit* projection,RebaseInputProbe probe);
// Read-only observer of an assembled half-step. incoming is the actual
// pre-WKB magnetic content, including all accepted C marks before M_final.
struct CutObserver {
  virtual ~CutObserver() = default;
  virtual void MaterialCut(const A4::Cell& rebased,const PW::Cell& physical,
      const WKB::FourBins& incoming,double durationS)=0;
  virtual void Mark(A4::Mark mark)=0;
};
A4::Outcome OuterStep(ChronologyState* state,double dtS);
A4::Outcome OuterStep(ChronologyState* state,double dtS,CutObserver* observer);
} } } }
#endif
