#ifndef SRCSEP_TEST_SEP_A5_MATERIAL_MAP_H
#define SRCSEP_TEST_SEP_A5_MATERIAL_MAP_H

#include "../util/sep_resonant_collision.h"

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5 {

enum class MaterialFlow { Static, PerpendicularExpansion, IncompressibleExtension };

struct MaterialMapResult {
  Transport::Status status;
  Transport::ResonantCollision::Particle particle; // local plasma frame, SI
  double displacementM = 0; // signed physical arc displacement along B
  unsigned providerEvaluations = 0;
  unsigned randomDraws = 0;
};

// Prepare one material half step from beginS to beginS+durationS (plasma
// seconds) on the homogeneous on-axis field line. ratePerS is 0 for S,
// H for P, and a0 in a(t)=a0/(1+a0*t) for X. The caller supplies the same
// speed of light used by its particle/collision inputs. A failure returns
// its input particle and zero displacement. The driver owns all publication,
// position selection (only X1 uses the displacement), wave and clock state.
MaterialMapResult MapMaterialHalfStep(const Transport::ResonantCollision::Particle& initial,
    MaterialFlow flow, double ratePerS, double beginS, double durationS, double cMPerS);

} } } }
#endif
