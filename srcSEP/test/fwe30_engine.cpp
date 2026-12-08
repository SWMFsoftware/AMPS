#include "fwe30_engine.h"
#include "fwe29_p1.h"
#include "fwe29_p1_fixture.h"

#include <cmath>
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>

namespace A = SEP::Validation::FiniteWaveEnergy::A5;
namespace E = SEP::Validation::FiniteWaveEnergy::A4;
namespace D = Fwe29P1Deck;
namespace {
using Stream = SEP::Transport::KeyedRandomStream;
constexpr double C = 299792458., Mass = 1.67262192369e-27, Charge = 1.602176634e-19;
constexpr double B = 5e-9, Va = 4e5;
constexpr double P = 1.3410851838722331e-20, Y = 3.0728121842391393e-20;

double TotalEnergy(double parallel, double perpendicular) {
  return C * std::hypot(Mass*C, std::hypot(parallel, perpendicular));
}

E::RC::Particle Draw(Stream& random) {
  const double gamma = 1 / std::sqrt(1 - (Va/C)*(Va/C));
  const double base = TotalEnergy(P, Y);
  const double shift = Va*base/(C*C);
  const double plusMomentum = std::hypot(gamma*(P-shift), Y);
  const double minusMomentum = std::hypot(gamma*(P+shift), Y);
  for (unsigned attempt = 0; attempt < 10000; ++attempt) {
    // F2's independent Gaussian offsets in C_sigma = E - sigma Va p_parallel
    // have widths corresponding to 0.02 in the opposite wave-frame pitch.
    // Reconstruct the SI momentum on the mass shell using energy differences.
    const double dpPlus = 2*Va*gamma*minusMomentum*0.02*random.Normal01();
    const double dpMinus = 2*Va*gamma*plusMomentum*0.02*random.Normal01();
    const double de = (dpPlus + dpMinus)/2;
    const double dp = (dpMinus - dpPlus)/(2*Va);
    const double y2 = Y*Y + de*(2*base+de)/(C*C) - dp*(2*P+dp);
    if (y2 <= 0) continue;
    const double x = P+dp, y = std::sqrt(y2);
    const double boost = Va*TotalEnergy(x,y)/(C*C);
    const double plus = gamma*(x-boost), minus = gamma*(x+boost);
    const double root = gamma*Charge*B;
    // Condition on positive wave-frame pitch and both right-hand
    // resonance roots k_res = gamma*q*B/p_parallel' within the seeded bin.
    if (D::Klo*plus <= root && root <= D::Khi*plus &&
        D::Klo*minus <= root && root <= D::Khi*minus) {
      E::RC::Particle p;
      p.massKg = Mass;
      p.chargeC = Charge;
      p.parallelMomentumKgMPerS = x;
      p.perpendicularMomentumKgMPerS = y;
      return p;
    }
  }
  throw std::runtime_error("FWE30 conditioned draw limit reached");
}

void Check(const E::Outcome& outcome) {
  if (!outcome.status.ok()) throw std::runtime_error(outcome.status.message);
}

void Replica(std::ostream& output, std::uint64_t seed, unsigned id) {
  // Separate replica, Gaussian and collision stream domains. Every particle
  // key belongs to one global replica regardless of MPI rank or shard.
  const auto replicaSeed = Stream(seed,id,UINT64_C(0x4657453330524550),0).SaveState().keyIdentity;
  std::vector<E::ParticleInput> particles;
  particles.reserve(D::Particles);
  for (unsigned i = 0; i < D::Particles; ++i) {
    E::ParticleInput input;
    input.key = static_cast<std::uint64_t>(id)*D::Particles+i+1;
    Stream random(replicaSeed,input.key,UINT64_C(0x4657453330494e49),0);
    input.particle = Draw(random);
    input.weight = D::Weight;
    input.maximumPitchStep = 1./256;
    particles.push_back(input);
  }
  auto state = MakeFwe29P1State(particles,replicaSeed);
  // Two full M(dt/2)-C(dt)-M(dt/2) transactions integrate to T.
  // During C the background is held at its midpoint, with jump rates
  // re-evaluated as particles debit the shared magnetic-energy stores.
  for (unsigned step=0; step<2; ++step) {
    A::OuterTransaction transaction;
    Check(A::StartOuter(state,D::T/2,&transaction));
    while (transaction.phase==A::OuterPhase::Collision)
      Check(A::AdvanceCollision(&transaction));
    Check(A::FinishOuter(&transaction,&state));
  }

  const auto& cell=state.engines.at(0);
  auto ratio = [&](unsigned component, double initial) {
    const auto& budget = cell.budgets.at(component).at(0);
    return (budget.hiJ+budget.loJ)/initial;
  };
  // Read both physical magnetic budgets. The factor two for total
  // Alfvén-wave energy cancels in each ratio. Equal weights make the
  // reported mean kinetic energy (J per proton) an arithmetic mean.
  long double sum=0;
  for (const auto& item:cell.particles) {
    const auto& p=item.particle;
    const long double x=p.parallelMomentumKgMPerS,y=p.perpendicularMomentumKgMPerS;
    const long double mass=p.massKg,p2=x*x+y*y;
    sum+=p2/(mass*(1+std::sqrt(1+p2/(mass*mass*C*C))));
  }
  const auto plus=ratio(1,D::Wplus), minus=ratio(3,D::Wminus), mean=sum/D::Particles;
  if (!std::isfinite(plus) || !std::isfinite(minus) || !std::isfinite(mean))
    throw std::runtime_error("nonfinite FWE30 replica result");
  output<<id<<','<<plus<<','<<minus<<','<<mean<<'\n';
}
}

void Fwe30::WriteShard(std::ostream& output, std::uint64_t seed, unsigned begin, unsigned end) {
  const unsigned limit = seed == BoundedSeed ? 8 : Replicas;
  if (begin > end || end > limit) throw std::invalid_argument("invalid FWE30 global range");
  output<<std::setprecision(std::numeric_limits<long double>::max_digits10)
        <<"id,plus_T,minus_T,mean_E\n";
  for (unsigned id=begin; id<end; ++id) {
    try {
      Replica(output,seed,id);
    } catch (const std::exception& e) {
      throw std::runtime_error("FWE30 replica "+std::to_string(id)+": "+e.what());
    }
  }
  if (!output) throw std::runtime_error("cannot write FWE30 shard");
}
