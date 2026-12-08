#include "fwe26_engine.h"
#include "fwe29_p1_fixture.h"
#include "../util/sep_finite_wave_a4_engine.h"

#include <cmath>
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>

namespace {
namespace E = SEP::Validation::FiniteWaveEnergy::A4;
namespace D = Fwe29P1Deck;
using Particle = E::RC::Particle;
using Stream = SEP::Transport::KeyedRandomStream;
constexpr double c = 299792458, m = 1.67262192369e-27, q = 1.602176634e-19;
constexpr double vA = 4e5, field = 5e-9, sigma = .02;
constexpr double p0 = 1.3410851838722331e-20, y0 = 3.0728121842391393e-20;
const double gammaA = 1 / std::sqrt(1 - (vA / c) * (vA / c));

// These are the two *physical* edges and magnetic contents frozen in F2.
// Unlike P1, F2 has no material mapping and no bin projection at its T cut.
E::RC::Spectrum Spectrum() {
  E::RC::Spectrum s;
  s.identity = s.domain.provenance = "FWE26 canonical F2";
  s.domain.authority = E::RC::DomainAuthority::ValidationStudy;
  s.kEdgesPerM = {D::Klo, D::Khi};
  s.magneticEnergyJ = {{{0.}, {D::Wplus}, {0.}, {D::Wminus}}};
  s.polarizationResolved = true;
  s.volumeM3 = 1e6;
  s.meanMagneticFieldT = field;
  s.alfvenSpeedMPerS = vA;
  s.vacuumPermeabilityHPerM = 1.256637062e-6;
  s.generation = 1;
  return s;
}

Particle Draw(Stream& stream, unsigned& redraws) {
  const double e0 = c * std::hypot(m * c, std::hypot(p0, y0));
  const double pPlus = std::hypot(gammaA * (p0 - vA * e0 / (c*c)), y0);
  const double pMinus = std::hypot(gammaA * (p0 + vA * e0 / (c*c)), y0);
  for (;;) {
    // The F2 Gaussian is in dC+ dC-, C± = E ∓ vA p_parallel.
    // A change of plus-frame pitch at fixed C+ changes C-; hence the
    // opposite orbit's momentum appears in each of the independent widths.
    const double dCp = 2*vA*gammaA*pMinus*sigma*stream.Normal01();
    const double dCm = 2*vA*gammaA*pPlus*sigma*stream.Normal01();
    const double de = (dCp + dCm)/2, dp = (dCm - dCp)/(2*vA);
    const double ySquared = y0*y0 + de*(2*e0+de)/(c*c) - dp*(2*p0+dp);
    if (ySquared > 0) {
      Particle p;
      p.massKg=m; p.chargeC=q;
      p.parallelMomentumKgMPerS=p0+dp;
      p.perpendicularMomentumKgMPerS=std::sqrt(ySquared);
      const double energy=c*std::hypot(m*c,std::hypot(p.parallelMomentumKgMPerS,
                                                      p.perpendicularMomentumKgMPerS));
      bool accepted=true;
      for (int sign : {1,-1}) {
        // For right helicity the resonant parallel momentum in the wave
        // frame is positive; its k = gammaA*q*B/p_parallel' is in the bin.
        const double pp=gammaA*(p.parallelMomentumKgMPerS-sign*vA*energy/(c*c));
        const double numerator=gammaA*q*field;
        accepted=accepted && pp>0 && D::Klo*pp<=numerator && numerator<=D::Khi*pp;
      }
      if (accepted) return p;
    }
    ++redraws;
  }
}

struct Moments { long double meanJ, sampleVarianceJ2; };
Moments Measure(const E::Cell& cell) {
  // Use K = c² p²/(E+mc²) to avoid subtracting the rest energy in
  // binary64. Rest energy is constant; K and E have the same variance.
  // Welford's centering gives the unbiased sample variance of equal weights.
  long double mean=0,m2=0;
  unsigned count=0;
  for (const auto& state:cell.particles) {
    const auto& p=state.particle;
    const long double x=p.parallelMomentumKgMPerS,y=p.perpendicularMomentumKgMPerS;
    const long double cp2=(x*x+y*y)*c*c, rest=static_cast<long double>(m)*c*c;
    const long double energy=cp2/(std::sqrt(rest*rest+cp2)+rest);
    const long double delta=energy-mean;
    mean+=delta/++count;
    m2+=delta*(energy-mean);
  }
  return {mean,m2/(count-1)};
}

void Accept(const E::Outcome& outcome,unsigned n,unsigned id) {
  if (!outcome.status.ok())
    throw std::runtime_error("FWE26 N="+std::to_string(n)+" replica="+std::to_string(id)+
      " particle="+std::to_string(outcome.particleKey)+": "+outcome.status.message);
}

void Replica(std::ostream& out,unsigned n,std::uint64_t effectiveSeed,unsigned id) {
  // Distinct global ordinal per (population,replica). Replicate the A4
  // ReplicaSeed convention. Each engine clock is then keyed internally by
  // its stable particle key r*N+i and the unmodified A4 operator ID.
  const unsigned ordinal=id+(n==64?0:14043);
  E::Config cfg;
  cfg.seed=Stream(effectiveSeed,ordinal,UINT64_C(0x4657454134524550),0).SaveState().keyIdentity;
  cfg.spectrum=Spectrum();
  std::vector<E::ParticleInput> inputs;
  unsigned redraws=0,events=0,plusEvents=0,depletions=0;
  for(unsigned i=0;i<n;++i) {
    E::ParticleInput p;
    p.key=static_cast<std::uint64_t>(id)*n+i;
    Stream initial(cfg.seed,p.key,UINT64_C(0x4657453236494e49),0);
    p.particle=Draw(initial,redraws);
    p.weight=4e6/n;
    p.maximumPitchStep=1./256;
    inputs.push_back(p);
  }
  E::Cell cell;
  Accept(E::Initialize(cfg,inputs,&cell),n,id);
  const auto start=Measure(cell);
  std::array<double,8> row{};
  for(unsigned cut=1;cut<=2;++cut) {
    // Each call commits at most one mark. Observe the same running cell at
    // T and 2T, preserving residual exponential depths and pinned orbits.
    for(;;) {
      const auto event=E::Advance(&cell,cut*D::T);
      Accept(event,n,id);
      if (!event.jumped) break;
      ++events;
      plusEvents+=event.branch==E::RC::Branch::AlongB;
      depletions+=event.transfer.depletion;
    }
    const auto now=Measure(cell);
    const auto k=3*(cut-1);
    row[k]=cell.spectrum.magneticEnergyJ[1][0]/D::Wplus;
    row[k+1]=cell.spectrum.magneticEnergyJ[3][0]/D::Wminus;
    row[k+2]=static_cast<double>(now.sampleVarianceJ2-start.sampleVarianceJ2);
    row[5+cut]=static_cast<double>(now.meanJ-start.meanJ);
  }
  out<<id;
  for(double value:row) {
    if (!std::isfinite(value)) throw std::runtime_error("nonfinite FWE26 summary");
    out<<','<<value;
  }
  out<<','<<events<<','<<plusEvents<<','<<depletions<<','<<redraws<<'\n';
}
}

void WriteFwe26Shard(std::ostream& out,unsigned n,std::uint64_t seed,unsigned begin,unsigned end) {
  if((n!=64 && n!=256) || begin>end || end>(n==64?14043U:3928U))
    throw std::invalid_argument("invalid FWE26 population or global range");
  out<<std::setprecision(std::numeric_limits<double>::max_digits10)
     <<"id,plus_T,minus_T,dvar_T,plus_2T,minus_2T,dvar_2T,delta_mean_E_T,delta_mean_E_2T,"
       "events,plus_events,depletions,redraws\n";
  for(unsigned id=begin;id<end;++id) Replica(out,n,seed,id);
  if(!out)throw std::runtime_error("unwritten FWE26 shard");
}
