#ifndef SRCSEP_TEST_A5_G4_ENSEMBLE_H
#define SRCSEP_TEST_A5_G4_ENSEMBLE_H
#include "sep_a5_chronology.h"

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5 {
// Energy fields are final magnetic joules, before multiplying by the
// depth indicator. Statistics retain every overflow in their denominator.
struct G4Sample {
  unsigned events=0,plusEvents=0;
  double plusJ=0,minusJ=0,maximumRateRelative=0,maximumCompressionRelative=0;
  double maximumCompressionBoundFraction=0;
  unsigned rateChecks=0,compressionChecks=0;
};
class G4Ensemble {
public:
  G4Ensemble(bool pair,unsigned cuts,G4Control mode);
  G4Sample Run(std::uint64_t effectiveSeed,unsigned replica) const;
private:
  ChronologyDeck deck;
  std::shared_ptr<const PW::Snapshot> origin;
  std::vector<std::vector<A4::ParticleInput>> particles;
  unsigned cuts;
  double dtS;
};
} } } }
#endif
