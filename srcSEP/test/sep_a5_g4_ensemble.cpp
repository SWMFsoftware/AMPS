// FWE27 statistical sample and independent, deterministic cut observations.
// The time integrator is the actual assembled A5 driver including WKB, the
// A4 collision clocks, shared wave-bin budgets and their signed ledgers.
#include "sep_a5_g4_ensemble.h"
#include "sep_a5_g4_deck.h"
#include "../util/sep_finite_wave_a5_simulator.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5 {
namespace {
namespace D=G4Physical;
namespace Independent=A5Simulator;
struct Audit:CutObserver {
  G4Sample sample;
  double expansion;
  explicit Audit(double h):expansion(h) {}
  void Mark(A4::Mark mark) override {
    ++sample.events;
    if(mark==A4::Mark::PlusMinus||mark==A4::Mark::PlusPlus)++sample.plusEvents;
  }
  static double Relative(long double observed,long double expected) {
    if(!std::isfinite(observed)||!std::isfinite(expected))throw std::runtime_error("nonfinite cut operand");
    if(expected==0)return observed==0?0:std::numeric_limits<double>::infinity();
    return static_cast<double>(std::fabs((observed-expected)/expected));
  }
  void MaterialCut(const A4::Cell& engine,const PW::Cell& physical,const WKB::FourBins& incoming,double duration) override {
    // The geometric P-map has integral(div U)=2 H tau. With no spatial
    // flux, no k shift and one physical k bin, W_after=W_before exp(-H tau).
    // The input is the projected collision budget supplied to WKB, never
    // an estimate from a previous material half-step. Include exact zeros.
    const long double factor=std::exp(-static_cast<long double>(expansion)*duration);
    for(unsigned a=0;a<4;++a) {
      const double rel=Relative(physical.magneticEnergyJ[a][0],factor*incoming[a][0]);
      sample.maximumCompressionRelative=std::max(rel,sample.maximumCompressionRelative);
      // Nonzero: a double integrated gradient, exp in long double, and
      // one rounded output. Four binary64 unit roundoffs cover these ops
      // for H*tau<=0.1 on this frozen deck; three fewer for exact zeros.
      sample.maximumCompressionBoundFraction=std::max(sample.maximumCompressionBoundFraction,
          rel/(2*std::numeric_limits<double>::epsilon()));
      ++sample.compressionChecks;
    }
    const auto& edges=engine.spectrum.kEdgesPerM;
    for(const auto& p:engine.particles) {
      Independent::RateSpectrum bins;
      for(unsigned b=0;b<2;++b) {
        // Each signed branch has one occupied right-handed (zeta>0) bin.
        bins[b]={edges[0],edges[1],physical.magneticEnergyJ[2*b+1][0]};
      }
      const auto reference=Independent::EvaluateRates(
        {p.particle.parallelMomentumKgMPerS,p.particle.perpendicularMomentumKgMPerS},
        {physical.alfvenSpeedMPerS,physical.meanMagneticFieldT,physical.volumeM3},
        bins,p.input.weight,p.input.maximumPitchStep);
      for(unsigned m=0;m<4;++m) {
        sample.maximumRateRelative=std::max(sample.maximumRateRelative,
            Relative(p.ratesPerS[m],reference[m].perS));
        ++sample.rateChecks;
      }
    }
  }
};
}
G4Ensemble::G4Ensemble(bool pair,unsigned n,G4Control mode):cuts(n) {
  if(cuts!=2&&cuts!=4)throw std::invalid_argument("G4 requires two or four steps");
  const double* edges=pair?D::Pair_k_edges_per_m:D::Single_k_edges_per_m;
  const double* waves=pair?D::Pair_initial_plus_minus_magnetic_J:D::Single_initial_plus_minus_magnetic_J;
  const double* mom=pair?D::Pair_initial_p_parallel_perp_kg_m_s:D::Single_initial_p_parallel_perp_kg_m_s;
  const double pitch=pair?D::Pair_pitch_step:D::Single_pitch_step;
  const double horizon=pair?D::Pair_horizon_s:D::Single_horizon_s;
  const double rate=pair?D::Pair_expansion_per_s:D::Single_expansion_per_s;
  PW::Initialization in;
  in.grid.centersPerM={std::sqrt(edges[0]*edges[1])};
  in.grid.logWidth=std::log(edges[1]/edges[0]);
  in.plus.known=in.minus.known=true;in.plus.leftFraction=in.minus.leftFraction=0;
  in.plus.provenance=in.minus.provenance="G4 positive resonant wave-frame pitch";
  in.initializerProvenance=in.backgroundIdentity=in.configurationFingerprint=D::Sha256;
  in.vacuumPermeabilityHPerM=D::permeability_H_m;in.geometryGeneration=1;
  PW::InitialCell c;c.volumeM3=D::volume0_m3;c.meanMagneticFieldT=D::B0_T;
  c.massDensityKgM3=std::pow(c.meanMagneticFieldT/D::alfven0_m_s,2)/in.vacuumPermeabilityHPerM;
  c.ePlusJ=waves[0];c.eMinusJ=waves[1];c.domain.authority=A4::RC::DomainAuthority::ValidationStudy;
  c.domain.provenance=in.initializerProvenance;
  in.cells={c};
  const auto initialized=PW::PrepareInitialization(in);
  if(!initialized.status.ok())throw std::runtime_error(initialized.status.message);
  origin=initialized.snapshot;particles.resize(1);
  for(unsigned i=0;i<(pair?2U:1U);++i) {
    A4::ParticleInput p;p.key=i+1;p.weight=D::represented_protons;p.maximumPitchStep=pitch;
    p.particle.massKg=D::mass_kg;p.particle.chargeC=D::charge_C;
    p.particle.parallelMomentumKgMPerS=mom[2*i];p.particle.perpendicularMomentumKgMPerS=mom[2*i+1];
    particles[0].push_back(p);
  }
  deck.g4Control=mode;deck.tube.flow=MaterialFlow::PerpendicularExpansion;deck.tube.ratePerS=rate;
  // Only local compression is active. Length drops out of this homogeneous
  // spectral-only model; use the documented 2e8 m one-cell tube convention.
  deck.tube.faceLabelsM={0,2e8};deck.tube.spectralOnly=true;deck.exactPerpendicularParticleMap=true;
  dtS=horizon/cuts;
}
G4Sample G4Ensemble::Run(std::uint64_t seed,unsigned replica) const {
  Transport::KeyedRandomStream perReplica(seed,replica,UINT64_C(0x4657454134524550),0);
  ChronologyState state;
  auto outcome=InitializeChronology(deck,origin,origin,perReplica.SaveState().keyIdentity,particles,{},&state);
  Audit audit(deck.tube.ratePerS);
  for(unsigned i=0;i<cuts&&outcome.status.ok();++i)outcome=OuterStep(&state,dtS,&audit);
  if(!outcome.status.ok())throw std::runtime_error("G4 replica "+std::to_string(replica)+
      " failed after cut "+std::to_string(state.step)+" at stage "+std::to_string(static_cast<int>(outcome.stage))+
      ": "+outcome.status.message);
  const auto& energy=state.snapshot->cells.front().magneticEnergyJ;
  audit.sample.plusJ=energy[0][0]+energy[1][0];audit.sample.minusJ=energy[2][0]+energy[3][0];
  return audit.sample;
}
} } } }
