#ifndef SRCSEP_UTIL_SEP_B9_LEGACY_EXCHANGE_H
#define SRCSEP_UTIL_SEP_B9_LEGACY_EXCHANGE_H

#include "sep_b8_legacy_rates.h"
#include <array>
#include <memory>

namespace SEP { namespace Turbulence { namespace LegacyExchange {

// Plasma-frame velocities in m/s. The signed component is along the native
// line. Frame::orientation converts it to the field direction.
struct Velocity {
  double parallel = 0;
  double normal = 0;
  Velocity() = default;
  Velocity(double alongLine, double transverse) : parallel(alongLine), normal(transverse) {}
};

struct Frame {
  LegacyRates::Background plasma;
  int branch = 0, orientation = 0;
  long double alfven = 0, gamma = 0;
};
Transport::Status PrepareFrame(const LegacyRates::Background& plasma, int branch,
                              int orientation, Frame* frame);

struct Orbit {
  long double momentum = 0; // wave-frame magnitude [kg m/s]
  long double pitch = 0;    // cosine along the propagation branch
  long double kinetic = 0; // plasma-frame kinetic energy per proton [J]
  long double parallelMomentum = 0; // field-relative plasma momentum [kg m/s]
};
Transport::Status Decode(const Frame& frame, Velocity velocity, Orbit* orbit);
Velocity Encode(const Frame& frame, long double momentum, long double pitch);

// Non-numerical physical outcomes travel separately from invalid inputs.
// The original state is returned for a refusal or zero request.
enum class Outcome { Zero, Applied, Unresolved, Resolution };
struct Exchange {
  Transport::Status status;
  Outcome outcome = Outcome::Zero;
  Velocity velocity;
  double magneticJ = 0;
  long double requestTotalJ = 0, growthCapacityJ = 0, dampingCapacityJ = 0;
  long double lowerPitch = 0, upperPitch = 0, residualJ = 0, toleranceJ = 0;
};

// bin=-1 uses the connected component of the whole physical slab.
// floorJ is kinetic energy per physical proton. requestTotalJ is positive
// for wave growth and twice the change in the stored magnetic energy.
Exchange Propose(const Frame& frame, Velocity before, double weight,
                 int bin, double waveJ, long double requestTotalJ, double floorJ = 0);
long double ReadbackAllowance(double weight, const Orbit& before, const Orbit& after,
                              long double summedMagneticOperandsJ);

// An explicitly supplied within-bin physical spectrum (arbitrary units).
// Knots are model coefficients for a continuous piecewise-linear function
// on ONE connected support in k [rad/m]. Its absolute scale cancels in
// S(k)/integral_bin S dk. This type does not interpolate instrument data.
// Construction integrates each clipped bin exactly and publishes only a
// fully checked immutable object, safe to share across a frozen host step.
class ResolvedShape {
 public:
  using Edges=std::array<double,LegacyRates::SpectralBins+1>;
  static Transport::Status Prepare(const Edges& edges, const std::vector<double>& knots,
                                   const std::vector<double>& values,
                                   std::shared_ptr<const ResolvedShape>* result);
  long double Value(long double k) const;
  int Bin(long double k) const;
  const Edges& edges() const { return edges_; }
  double low() const { return knots_.front(); }
  double high() const { return knots_.back(); }
  long double integral(std::size_t bin) const { return integrals_.at(bin); }
 private:
  ResolvedShape()=default;
  Edges edges_{};
  std::vector<double> knots_,values_;
  std::array<long double,LegacyRates::SpectralBins> integrals_{};
};

struct PitchMesh {
  long double momentum = 0;
  std::vector<long double> pitch;
  std::vector<int> linkBin; // native supported bin, or -1 for a physical gap
};
Transport::Status BuildPitchMesh(const Frame& frame, long double momentum,
                                double maximumSpacing, PitchMesh* mesh,
                                const ResolvedShape* shape=nullptr);

// Frozen host-interval spectrum, in magnetic J. Bin energy is reconstructed
// with the approved within-bin slab shape. Integrated energy uses the same
// physical shape normalized over the whole support.
struct FrozenWaves {
  bool resolved = false;
  std::shared_ptr<const ResolvedShape> shape; // absent for the original B6 slab
  double volumeM3 = 0;
  std::array<double, LegacyRates::SpectralBins> magneticJ{};
};
using WorkByBin = std::array<long double, LegacyRates::SpectralBins>;

struct LinkRates {
  long double leftPerS = 0, rightPerS = 0;
};
Transport::Status RateTable(const Frame& frame, const PitchMesh& mesh, const FrozenWaves& waves,
                            std::vector<LinkRates>* rates);

// One allowed pitch jump in a specified wave frame. The canonical momentum
// and its certified pitch are caller-owned. No projection, random draw or
// shared wave update occurs in evaluating the outgoing generator.
struct PitchJump {
  long double hostRatePerS = 0;
  long double destinationPitch = 0;
  int magneticBin = -1;
};
struct BranchJumps {
  PitchJump left, right;
};
Transport::Status OutgoingSlabJumps(const Frame& frame, long double momentum,
                                    long double pitch, double maximumSpacing,
                                    const FrozenWaves& waves, BranchJumps* result,
                                    long double boostPitchError=0);

// A marked transition carries its destination in the firing wave frame.
// Retaining that node avoids decoding an edge from rounded PIC velocities.
// Array order is (+ left, + right, - left, - right), relative to B.
struct SlabMark {
  int branch = 0;
  long double momentum = 0;
  PitchJump link;
  long double magneticJ = 0; // signed change for the full represented particle
};
struct SlabGenerator {
  std::array<SlabMark,4> marks;
  long double totalPerS = 0;
};
Transport::Status BuildSlabGenerator(const Frame& last, long double momentum,
                                     long double pitch, double weight, double spacing,
                                     const std::array<FrozenWaves,2>& waves,
                                     SlabGenerator* result);

// One committed particle in a homogeneous, stationary resolved slab.
// The three optical-clock states distinguish a fresh draw, positive
// residual depth, and an event exactly due at the left endpoint.
struct SlabParticle {
  int branch = 0;
  long double momentum = 0, pitch = 0, opticalDepth = 0;
  bool due = false;
  double weight = 0;
  Transport::KeyedRandomStream random;
  explicit SlabParticle(const Transport::KeyedRandomStream& stream) : random(stream) {}
};
struct SlabBatch {
  std::vector<SlabParticle> particles; // stable physical order supplied by owner
  std::array<FrozenWaves,2> waves;
  std::array<WorkByBin,2> magneticChangeJ{}; // requested particle exchange this interval
  std::uint64_t events = 0;
  long double particleChangeJ=0, actualMagneticChangeJ=0, externalHoldingJ=0;
  long double residualJ=0, allowanceJ=0;
};

// Optional diagnostic of a rejected publication in a stationary slab. The
// candidate E_B,new = E_B,old + ΔE_B must be nonnegative and representable in
// the native magnetic store. Report the first offending bin in publication
// order (+ then −, increasing bin), independently of the committed state.
// branch==0 indicates no per-bin publication failure on this invocation.
struct SlabDebitFailure {
  int branch=0, bin=-1;
  double beforeJ=0;
  long double requestedChangeJ=0;
};
// Optional diagnostic for the accepted interval, in signed magnetic joules
// on the (+,-) branches. For each particle holding its current phase for dt,
// accumulate dt sum_m r_m deltaE_B,m for the possible marks of each branch.
// This predictable integral estimates ensemble mean work; only realized
// jumps pay the wave stores. The output is replaced once on success and
// untouched on refusal. If the optional sum exceeds long-double range,
// the affected component is NaN and its consumer must report an unresolved
// diagnostic. Diagnostic range does not change particle/wave acceptance.
Transport::Status AdvanceSlabBatch(const LegacyRates::Background& plasma,int orientation,
                                   double spacing,long double durationS,bool frozen,
                                   SlabBatch* state, SlabDebitFailure* debitFailure=nullptr,
                                   std::array<long double,2>* predictableMagneticJ=nullptr);

struct ScatterStep {
  Transport::Status status;
  std::size_t state = 0;
  std::uint64_t events = 0;
  long double displacementM = 0;
  long double minimumDisplacementM = 0, maximumDisplacementM = 0;
  long double remainingOpticalDepth = 0;
  WorkByBin magneticChangeJ{};
};
struct ScatterEvent {
  long double elapsedS; // elapsed host time since the start of this interval
  std::size_t from,to;   // exact wave-frame pitch nodes
  int bin;
  // Inputs and signed magnetic work of the accepted mark. Recorded only
  // by the optional observer, before reduction or publication to the owner.
  long double leftPerS,rightPerS,magneticJ;
};
// A piecewise constant-velocity trajectory under a frozen wave snapshot.
// The random stream is caller-owned scratch until the native batch commits.
ScatterStep Scatter(const Frame& frame, const PitchMesh& mesh, const std::vector<LinkRates>& rates,
                    std::size_t state, double weight, double hostDurationS,
                    Transport::RandomStream& random, long double opticalDepth = 0,
                    std::vector<ScatterEvent>* events = nullptr);

} } }
#endif
