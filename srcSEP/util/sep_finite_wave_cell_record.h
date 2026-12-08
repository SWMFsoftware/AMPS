// Shared canonical serialization for the A4 rollback table and A5 replay.
// Include scientific values and keyed state, never addresses or ABI padding.
#ifndef SRCSEP_FINITE_WAVE_CELL_RECORD_H
#define SRCSEP_FINITE_WAVE_CELL_RECORD_H
#include "sep_finite_wave_a4_engine.h"
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
namespace FweCellEvidence {
namespace FWE=SEP::Validation::FiniteWaveEnergy;
namespace A4=FWE::A4;
namespace RC=A4::RC;
inline void Encode(std::ostream& out, const RC::Particle& p) {
  out << p.massKg << ',' << p.chargeC << ',' << p.parallelMomentumKgMPerS
      << ',' << p.perpendicularMomentumKgMPerS << ';';
}

inline void Encode(std::ostream& out, const RC::Orbit& o) {
  out << static_cast<unsigned>(o.branch) << ',' << o.massKg << ',' << o.chargeC
      << ',' << o.waveSpeedMPerS << ',' << o.waveGamma << ',' << o.energyInWaveFrameJ
      << ',' << o.momentumInWaveFrameKgMPerS << ',' << o.invariantJ
      << ',' << o.initialWavePitch << ',' << o.stationaryInWaveFrame << ';';
}

inline void Encode(std::ostream& out, const A4::Budget& b) {
  out << b.hiJ << ',' << b.loJ << ',' << b.errorJ << ';';
}

inline void Encode(std::ostream& out, const FWE::BinAnchorState& b) {
  out << b.magneticEnergyJ << ',' << b.anchorWavePitch << ',' << b.anchorMagneticJ << ';';
  Encode(out,b.sharedBudget);
}

inline void Encode(std::ostream& out, const A4::Clock& c) {
  out << c.anchorTimeS << ',' << c.anchorOpticalDepth << ',' << c.ratePerS
      << ',' << c.deadlineS << ',' << c.armed << ',' << c.paused << ',' << c.due << ';';
}

inline void Encode(std::ostream& out, const FWE::OneBinTarget& t) {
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

inline void Encode(std::ostream& out,const FWE::MultiBinOptions& options) {
  out << static_cast<unsigned>(options.helicity) << ',' << options.lowerWavePitch << ','
      << options.upperWavePitch << ',' << options.maximumPitchStep << ',' << options.particleWeight
      << ',' << options.maximumHalvings << ',' << options.lowerStops << ',' << options.upperStops
      << ',' << static_cast<unsigned>(options.control) << ',' << options.sharedBudget << ';';
}

inline std::string StateRecord(const A4::Cell& cell) {
  // Representation-preserving checkpoint witness. Hex floating output
  // includes the sign of zero and avoids reading indeterminate long-double
  // padding. Every potentially changed row of plan 4.6 appears here.
  std::ostringstream record;
  record.imbue(std::locale::classic());
  record << std::setprecision(std::numeric_limits<long double>::max_digits10);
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

}
#endif
