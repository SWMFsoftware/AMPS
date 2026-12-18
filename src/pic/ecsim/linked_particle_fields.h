#pragma once

// The opt-in scalar CPU verification builds compile this interface.
// The driver installs its sampler for one synchronous MoveParticles call.
// It fills Gaussian NORM E at the solve midpoint and B at the old field
// level, evaluated at the stored half-step position. No AMPS field buffer
// is repurposed. The ordinary host Lapenta2017 integrator consumes the
// values directly and owns the trajectory and particle-list updates.
namespace PIC::Mover::LinkedParticleFields {
using Sampler = void (*)(long, const double*, double*, double*);
inline Sampler sample = nullptr;
// Verification may record the actual velocity proposed by Lapenta
// before boundary handling or particle exchange can change the record.
inline void (*observeVelocity)(long,const double*) = nullptr;
// Optional passive accounting just before deletion by the open-domain
// Lapenta path. The observer receives the straight drift segment and the
// velocity delivered by the full kick, in mover units. It must not
// allocate/deallocate the particle, modify its state or call MPI.
inline void (*observeDomainLoss)(long,const double*,const double*,const double*,
                                  double representedWeight) = nullptr;
}

namespace PIC::FieldSolver::Electromagnetic::ECSIM::LinkedAdvance {
// When installed, the application provides one complete field advance
// before the ordinary mover sweep. It assembles moments from the final
// owner lists at entry, after AMPS has completed both particle exchanges.
// The native field update and its deposit are then bypassed together.
inline void (*step)() = nullptr;
inline void (*afterExchange)() = nullptr;
}
