#ifndef SRCSEP_UTIL_SEP_FINITE_WAVE_JUMP_VALIDATION_H
#define SRCSEP_UTIL_SEP_FINITE_WAVE_JUMP_VALIDATION_H

#include "sep_finite_wave_jump.h"
#include "sep_finite_wave_validation.h"

namespace SEP { namespace Testing {
// The dependency-light A1 binary does not link these RC-dependent callbacks.
std::vector<Descriptor> FiniteWaveJumpDescriptors();

namespace FiniteWaveFixture {
namespace FWE = Validation::FiniteWaveEnergy;
namespace RC = Transport::ResonantCollision;

// Construct the explicitly positive-k, single-bin along-B/right fixture from
// the approved SI inputs. The four-helicity spectrum remains a private value.
RC::Spectrum BuildSpectrum(const FWE::OneBinInput& input);
RC::Particle MakeOrbitSource();

// The stopped aperture is [1/4,3/4]. Meshes in the convergence study are
// exactly dyadic. The optional wrong drift is a controlled negative test.
// An invalid fixture raises an error before any path or random work.
FWE::OneBinContext MakeStoppedContext(double maxStep, bool wrongDrift=false);
// Anchor the affine magnetic budget W=a(r-zeta) at the exact depletion node.
FWE::OneBinState MakeStoppedState(const FWE::OneBinContext& context, double pitch);
}
} }

#endif
